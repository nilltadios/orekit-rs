# Adversarial check

Tries to prove wrong that this port gives the same bits as Orekit, on the branch `cloud-adversarial`, which starts at `merge-work` `28b0ad2` (2026-12-30). A container with 4 cores and 15 GB, quick builds unless
something else is said. "Series" is the number after `seed=`; none means the usual random numbers.

New tools for this:

- `HostileParity`: conversions, dates, gravity and files with numbers that no other comparison gives them (NaN, infinities, zeros of both signs, the smallest and largest numbers, eccentricities at 1, dates at
  the ends of 64 bits).
- `-Dorekit.odd=true`: gives the same strange numbers to the comparisons that draw their inputs from `EnvironmentCheck` or `ShapesParity`, once in twenty numbers. Without it their random numbers stay as they were.
  Such a run may fail for reasons that are no fault (see "Known differences with strange numbers"), so it is a tool for searching and not part of `tools/parity.sh`.
- `-Dtell=N`: `ShapesParity` and `SignalParity` print the first N cases that differ.

## Faults of the port

All are fixed on this branch unless the table says otherwise. "Case" is what fails without the fix and passes with it.

| No. | Fault | How to reproduce | Case |
|---|---|---|---|
| P1 | **Mean elements: wrong states before an event that changes the orbit.** Where an impulse brings other terms of the Earth's gravity in resonance, the osculating states inside the step before it left out the terms that are resonant for the new orbit instead of those for the old one: 0.2 m in the semi-major axis, 7e-7 in the eccentricity vector. Orekit shows a step before it handles the event at its end; the port converted its output after it. Events and final states were right. | `AimParity 200 mean "tesseral 4x4" seed=1`, case 15 | `MeanEventsParity`, "resonances that change" |
| P2 | **Gravity: one place that is not a number spoils all later ones.** `GravityWork` kept numbers from call to call, which are multiplied by factors of zero: after NaN they stay NaN. Every later acceleration, matrix, potential and height of the geoid with the same work space was NaN. Propagations have a work space each, so satellites do not spoil each other. | gravity of degree 8 at 20,000 places, one in twenty of them strange: 49,350 of 60,000 values differed | `HostileParity`, "gravity after odd places" |
| P3 | **Numbers from inputs that are none.** Where Orekit uses `FastMath.max` or `min`, which give NaN for NaN, the port took the limit: an altitude that is NaN was sea level in the mapping functions of Niell and the global one and in GPT, a temperature that is NaN 0.01 degrees Celsius in the steam table, an elevation that is NaN the lowest one in the Saastamoinen models; the same in NeQuick, Klobuchar and NRLMSISE-00. | `TroposphereParity 5000 -Dorekit.odd=true` | the same |
| P4 | **A unit with some thousand parentheses ends the process** (stack overflow, SIGSEGV), also from a CCSDS file of some kB. Java throws a `StackOverflowError`. Now units may have 1000 parentheses within each other. | `RustUnits.text("(".repeat(5000) + "m" + ...)` | `UnitsParity`, "many parentheses" |
| P5 | Elements of a satellite that moves straight up or down, or rests: `Keplerian`, `Circular` and `Equinoctial::from_state` and `from_cartesian_orbit` gave elements of which some were numbers and others not, where Orekit throws. `Orbit` refused these already. Circular elements whose semi-major axis is not a number are refused too. | `HostileParity` | the same |
| P6 | Waypoints: `Circle::waypoints` panicked without points if there was more than one revolution, and took radii, periods and numbers of revolutions of zero or less, `linear` no points. Orekit refuses all of these. The bridge had refused them before the library saw them, so the comparison passed. Both give an `Option` now. | a circle with `points: 0, revolutions: 2` | `RelativeMotionParity` |
| P7 | A state moved between the same axes of a target lost the sign of a zero: Orekit hands back what it is given. | `RelativeMotionParity 20000` | the same |
| P8 | Dates: TAI-UTC of a date that is not a number was that of 2000 (32 s) and not the last one (37 s); calendar dates within a day of the ends of 64 bits were others than in Orekit, and `Scale::to_date_time` gave some date for an infinite one. | `HostileParity`, "odd dates" | the same |
| P9 | The clock of a receiver from a RINEX file whose `INTERVAL` is below zero: Orekit counts each satellite as a date and finds no clock, the port gave one. | `DamagedFilesParity 1500 903 -Ddamaged.numbers=true` | `HostileParity`, "an interval below zero" |
| P10 | The bridge made slices from null pointers for empty lists, which is undefined in Rust. | a library built with debug assertions; `DamagedFilesParity 400 77` | the same |
| P11 | `Footprint::new` with a distance of zero between its points never ended and took all memory; again only the bridge refused it. Now an error, as for more than 4 million points on an edge. | a step of 0 or 1e-300 | none: Orekit has the same fault |

## Faults of the comparisons and documents

| No. | Fault | State |
|---|---|---|
| C1 | `DamagedFilesParity` with `-Ddamaged.numbers=true` ran out of memory in series 902: a negative `INTERVAL` makes `bundleByDates` endless in Orekit like a missing one (F475), which the comparison did not know. | fixed |
| C2 | `RelativeMotionParity` never saw P6, since `src/ffi/relative.rs` checked the arguments itself. The checks are in the library now. A search of `src/ffi` for other functions that refuse a number themselves (`if .. < .. { return`) found only limits of the bridge itself and P11. | fixed |
| C3 | The README said that the client for casters and delays by the electron content of IGS messages are missing, though both are ported and compared, and that the interfaces with derivatives for control are. | fixed |
