# How pieces are ported

Goal: a dependency-free Rust port of Orekit whose results are bit-identical to Java and which is faster and uses less
memory. Java Orekit (`$OREKIT_REPO`, see `tools/env.sh`) is the reference and is never modified.

## Matching bits

- Keep the order of every floating-point operation. No fused multiply-add, no reassociation; `x / 3` is not `x * (1/3)`.
- Use `crate::math::fast` for FastMath and `Vector3` for Vector3D. `Vector3::combine([a, b], [u, v])` is
  `new Vector3D(a, u, b, v)`; `Vector3::dot`, `cross` and `linear_combination` are compensated sums like Hipparchus's.
- Adding or skipping a term that is exactly zero changes nothing. Anything shared between calls may be computed once.
- Orekit's usual frames interpolate, with a memory of earlier calls. The Rust frames are the exact ones. In tests give
  Java `new Frame(gcrf, new ExactEarth(false), "exact ITRF")`.
- Where Orekit has a bug, match it, and record it in `docs/UPSTREAM-FINDINGS.md` with a Java-only reproduction in
  `UpstreamFindings.java`. Describe the problem, not a fix. Only write down what the reproduction shows.
  `tools/java.sh UpstreamFindings <method> ...` runs only the named methods; use it instead of the whole program.
  On a branch, number new findings `NEW-1`, `NEW-2`, …; the merge gives them their numbers. Single letters are not safe: `C1`
  and `E1` are also gravity coefficients, satellites and signals.

## Checking

Each part has a `<Name>Parity.java` in `bridge/`, found and run by `tools/parity.sh`. It compares with Java on random
and edge-case inputs, exits with 0 only if every bit matches, and takes well under a minute. A new test should be shown
to fail when the Rust code is deliberately made slightly wrong.

## Style

Lean, readable Rust: short functions, plain names, comments only for what the code cannot say. No dependencies.
Hot loops allocate nothing. Portable code first: any AVX2 copy of a loop is chosen at run time and gives the same bits.

## Tools

`tools/build.sh`, `tools/cargo.sh check|test|clippy`, `tools/java.sh <Class>`, `tools/parity.sh`. Across worktrees,
two quick builds and two Java runs go at a time (a full build runs alone, and so does `tools/parity.sh` among the Java runs), so a command may pause before it starts. A time limit around a command counts
that pause too; each script says on its error output when it starts waiting and how long it waited.

While working, use `tools/quick.sh <Name>Parity`: it rebuilds in seconds and compares only the named parts with Java.
Its library is slower, so never take timings with it. Before a part is finished, run `tools/build.sh`, its own
comparison and the unit tests once with the full build. The full `tools/parity.sh` is for merging, or for a change to
code that other parts share.
