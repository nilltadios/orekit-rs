# orekit-rs

A Rust port of parts of [Orekit](https://www.orekit.org) with no external crates, plus a Java bridge so that both can
run in one program. Unless stated otherwise, results are bit-identical to Orekit 14.1-SNAPSHOT (commit `456fa3608`)
with Hipparchus 5.0. Orekit itself is not modified.

## What is ported

| Part | Rust | Checked against Java by |
|---|---|---|
| Elementary functions (`FastMath`), vectors, rotations | `src/math` | `MathParity` |
| TAI, TT, TDB, TCG, TCB, GPS, BeiDou, UTC, UT1, GMST; calendar | `src/time` | `TimeParity`, `FrameParity` |
| Two-line elements, SGP4 and SDP4 (TEME output) | `src/tle` | `TleParity` |
| Earth orientation (`finals2000A`), GCRF, CIRF, TIRF, ITRF with IERS 2010, ocean tides optional; TEME | `src/frames` | `FrameParity` |
| Sun, Moon and planets from JPL files | `src/bodies.rs` | `BodyParity` |
| Keplerian elements, anomalies, two-body motion | `src/orbits.rs` | `KeplerParity` |
| Equinoctial and circular elements, two-body motion | `src/orbits` | `ElementsParity` |
| Brouwer-Lyddane (with drag parameter M2) and Eckstein-Hechler models: mean elements, positions, velocities | `src/analytical` | `AnalyticalParity` |
| Gravity field (Holmes-Featherstone), Sun and Moon attraction, relativity, sunlight pressure with Earth shadow | `src/propagation` | `PropagationParity` |
| Solid and ocean tides (IERS 2010), with pole tides; FES2004 files as coefficients or water heights | `src/tides` | `TidesParity` |
| Ground coordinates, CSSI space weather, Harris-Priester and NRLMSISE-00 density, drag | `src/ellipsoid.rs`, `src/atmosphere` | `AtmosphereParity`, `PropagationParity` |
| Lambert's problem, with any number of revolutions | `src/lambert.rs` | `LambertParity` |
| SP3 precise orbits and clocks | `src/sp3.rs` | `Sp3Parity` |
| Broadcast orbits and clocks of GPS, Galileo, BeiDou, QZSS, NavIC and SBAS; GLONASS by numerical integration (Earth-fixed) | `src/gnss` | `GnssParity` |
| RINEX navigation files 2.0 to 4.02 (the orbits and clocks in them), YUMA and SEM almanacs | `src/gnss` | `GnssParity` |
| Dormand-Prince 8(5,3) in GCRF, events, output at chosen dates; integrates Cartesian coordinates | `src/propagation` | `PropagationParity` |
| The same, integrating equinoctial (Orekit's default), circular or Keplerian elements | `src/propagation` | `ElementsParity` |
| Ground stations: azimuth, elevation, range, range rate | `src/ground.rs` | `GroundParity` |
| Rise and set over many stations, eclipses, node crossings, for two-line elements and Keplerian orbits | `src/passes.rs` | `GroundParity` |
| ICGEM gravity files | `src/propagation/icgem.rs` | `GravityFileParity` |

Everything else in Orekit is **not** ported: elements that carry derivatives, accelerations, derivatives and
resets on the way in the analytical models, manoeuvres, attitude, tides of other bodies or conventions, estimation, most file
formats and event types. Station visibility has no refraction, terrain mask or antenna pattern, and events on numerically
integrated orbits are limited to those of `src/propagation`. From navigation files, ionosphere models, time offsets, Earth
orientation and the GLONASS L1OC and L3OC messages are skipped, and an unfinished message is an error, where Orekit fills
it up with defaults; writing RINEX files, the analytical GLONASS model and orbit fitting from broadcast elements are not
there either. Keep using Java for those.

## Running it

Needs Rust, JDK 25, a compiled Orekit checkout and an orekit-data folder; `tools/env.sh` says where they are.

| Command | Does |
|---|---|
| `tools/build.sh` | builds the library and the bridge |
| `tools/parity.sh` | runs every comparison with Java; exit status 0 only if all bits match |
| `tools/check-arch.sh` | the same for each x86-64 level this CPU has |
| `tools/java.sh TleBench` (or `FrameBench`, `PropagationBench`) | timings |
| `tools/bench-process.sh` | time, CPU and memory of whole processes |
| `tools/java.sh UpstreamFindings` | reproduces `docs/UPSTREAM-FINDINGS.md` using Java code only |

From Java, use `RustContext`, `RustTles`, `RustFrames`, `RustEphemeris`, `RustGravity`,
`RustTides`, `RustPropagation`, `RustKepler`, `RustElements`, `RustAnalytical`, `RustGround`, `RustWeather`, `RustLambert`, `RustSp3` and `RustGnss` in `bridge/`, next to
normal Orekit code.
Run with `--enable-native-access=ALL-UNNAMED -Dorekit.rs.lib=<path to liborekit_rs.so>`.

## Exact and fast

Orekit's ready-made ITRF interpolates between cached points, and its last digits depend on earlier calls. The Rust
transform is always the exact one, equal to `FramesFactory.getNonInterpolatingTransform`. Tides are exact too, like `SolidTides` and `OceanTides` built with fewer
than two interpolation points. For propagation there is also
an opt-in `fast` mode that interpolates precession-nutation on a fixed grid. It is not bit-identical: rotations differ
by at most 3.3e-16 rad (2 nm on the ground) over the 69 days tested by `examples/frames.rs`.

## Speed

Ryzen 7 7735HS, portable build, medians after warm-up, 2026-12-22; for broadcast orbits and files (`GnssParity`), the best of 6 to 12 rounds. Timings vary by some tens of percent between runs.

| Task | Orekit | Rust | Ratio |
|---|---|---|---|
| SGP4, low orbits, 1 thread | 372 ns/point | 101 ns/point | 3.7 |
| SDP4, geosynchronous, 1 thread | 752 ns/point | 201 ns/point | 3.7 |
| SDP4, 12-hour eccentric, 1 thread | 991 ns/point | 350 ns/point | 2.8 |
| GCRF to ITRF, exact, 1 thread | 70 us/date | 19 us/date | 3.8 |
| Broadcast orbits, 32 satellites at 1,000 dates, Earth-fixed, 1 thread | 1,110 ns/point | 153 ns/point | 7 |
| Same in GCRF with clocks, Orekit's usual frame against the exact one | 5,010 ns/point | 790 ns/point | 6 |
| 24 GLONASS satellites, one day in steps of 60 s, 1 thread | 88 ms | 5.2 ms | 17 |
| RINEX navigation file, 354 kB | 2.7 ms | 1.5 ms | 1.9 |
| One satellite-day, gravity 36x36, exact frames, 16 threads | 20.3 ms | 4.0 ms | 5.0 |
| Same, Orekit's usual frame against Rust `fast` | 2.07 ms | 0.51 ms | 4.0 |
| One satellite-day, gravity 120x120, usual against `fast` | 12.9 ms | 3.6 ms | 3.5 |

**Rust `exact` is slower than Orekit's usual frame** (4.0 against 2.1 ms at 36x36), because it evaluates 1,312
nutation terms at every step. Use `fast` unless matching bits matter.

Orekit allocates 350 to 940 bytes per SGP4/SDP4 point; the Rust loops allocate nothing per point.

Whole processes, including start-up and reading data (`tools/bench-process.sh`, 8 threads):

| Task | Program | Elapsed | CPU | Peak memory |
|---|---|---|---|---|
| 6,000 satellites, one day by the minute, TLE to ITRF | Orekit, default heap | 1.50 s | 9.1 s | 743 MB |
| | Orekit, heap limited to 96 MB | 1.54 s | 9.3 s | 181 MB |
| | Java with the Rust bridge | 0.55 s | 2.3 s | 107 MB |
| | Rust alone (`examples/catalogue.rs`) | 0.19 s | 1.5 s | 9 MB |
| 128 satellites, three days, gravity 36x36 | Orekit, default heap | 1.94 s | 14.6 s | 687 MB |
| | Java with the Rust bridge (`fast`) | 0.48 s | 2.3 s | 128 MB |

Java grows its heap while memory is free, so its default figures overstate what it needs; the 96 MB row is fairer.

## Generated files

`src/math/tables.rs`, `src/frames/series.rs`, `src/tides/tables.rs` and `src/propagation/dp853.rs` come from the `tools/gen*` scripts. The
last needs the Hipparchus sources: `tools/fetch-hipparchus-sources.sh <folder>`.

Licensed under Apache 2.0, like Orekit and Hipparchus; see `LICENSE.txt` and the `NOTICE` files.
