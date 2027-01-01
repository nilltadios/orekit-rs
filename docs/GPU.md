# Where a GPU could help

Nothing here has been run on a GPU; these are judgements from the CPU work, for a later decision.

| Work | Fit | Why |
|---|---|---|
| SGP4/SDP4 for many satellites and dates | Best | Points are independent, little data in, 6 numbers out. Low orbits need no tables beyond sine and cosine. 12-hour and 24-hour orbits step through resonance, so sort them into their own batch. |
| Gravity field for many satellites at once | Good at high degree | One set of coefficients shared by all; cost grows with degree squared. The sums must run in a fixed order to match bits, which is natural when each GPU lane is one satellite. |
| Numerical propagation of large sets | Good with the above | Satellites choose different step sizes, so lanes go idle. Grouping similar orbits helps. |
| State transition matrices and covariances of large sets | Good with the above | The matrix follows the steps of its orbit and multiplies the numbers per satellite by six to ten (7 to 43, or 67 with four parameters): small products of fixed size, without branches. It fills registers and memory sooner than the orbit alone. |
| Air density (NRLMSISE-00) for many satellites | Good | Several microseconds of plain arithmetic per point from about 2,000 constants and four inputs, always the same path above 450 km. Time, Earth orientation and space weather stay on the CPU, per date. |
| Station passes and eclipses | Fair | The regular checks are SGP4 plus a few rotations, the same for all satellites. Closing in on each event branches differently, so leave that to the CPU, which needs 0.2 to 0.5 ms per satellite for three days on 8 threads. |
| Event detectors for many satellites | Fair | The regular checks are independent and mostly plain geometry on one state. Each detector is another branch, and closing in on an event takes a different number of steps for every satellite: let the GPU do the regular checks and the CPU the exact dates. |
| Brouwer-Lyddane, Eckstein-Hechler | Good | Independent points, plain arithmetic, no tables. |
| Lambert's problem in bulk (porkchop plots) | Good | Independent problems; the number of iterations varies a little, so lanes wait for the slowest. |
| Tides | Fair | The field depends on the date only: compute it once on the CPU, then treat it as part of the gravity field. |
| NeQuick ionosphere | Good | The most expensive of the environment models: about 1 ms per signal path on one CPU core, and every path is independent. |
| JB2006, JB2008, DTM2000, ocean loading, geoid | Good | 0.7 to 30 us per point, all independent. |
| Troposphere, Klobuchar, IONEX maps, magnetic field | Poor | Below or around 1 us per point, so moving the data would cost more than the calculation. |
| Earth frames through the equinox | Good | The same kind of long sine and cosine series as the CIO-based ITRF, for independent dates; a table over time on the CPU often makes this unnecessary. |
| Manoeuvres | Fair | Each satellite breaks its integration at other dates, so batches run out of step. Impulses with common dates, as in Monte Carlo studies of one plan, fit well. |
| GNSS broadcast orbits | Fair | Independent points and little data, but a constellation has only some 130 satellites, so the CPU is rarely the limit. GLONASS integrates in fixed steps with a simple force, which also fits. |
| Files of any kind | Poor | Parsing is branches and memory traffic. |
| Combinations of GNSS observations, antenna corrections | Poor | A few operations per observation or about 0.1 us per direction; reading the file takes longer. |
| Conjunction screening (all pairs) | Good | Not ported; follows from batch SGP4. |
| Precession-nutation series | Poor | 1,312 terms, but one table every three hours serves every satellite, so the CPU cost is already gone in `fast` mode. |
| One satellite, one orbit | Poor | Steps depend on each other; the CPU wins. |
| Time scales, file reading | Poor | Integer work and branches, already fast. |

**Precision.** NVIDIA and AMD GPUs have 64-bit floats, usually much slower than 32-bit on consumer models. The formulas
avoid fused multiply-add, which GPU compilers may insert by default; that must be off to match bits, and division and
square root must be correctly rounded. Apple GPUs have no 64-bit floats, so matching bits is not realistic there.

**CPU to beat.** With 16 threads, SGP4 costs 13 ns/point and SDP4 24 to 41 ns/point (`TleBench` of the former Java bridge), so about
75 million low-orbit points per second. A GPU pays off only for larger batches than that serves comfortably.

**No external crates.** GPU code needs a vendor driver interface (CUDA, HIP, Vulkan or Metal). Keeping the crate free of
dependencies would mean declaring those interfaces by hand, or a separate optional crate.
