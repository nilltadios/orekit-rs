# Collision and Relative Motion with Derivatives (`collision-derivatives`)

Status tracker for the `collision-derivatives` branch (branched from `e8f0863098fe601a5ddd6c2433eacba4c5a5f09e`, targeting bit-identical parity with Orekit 14.1-SNAPSHOT `456fa3608` and Hipparchus 5.0).

## Completed Pieces

### Piece 1 — 2D Short-Term Collision Probability Methods with Derivatives
- **Commit**: `dbaa8d9` (`Port 2D short-term collision probability methods with derivatives`)
- **Ported**: `FieldProbabilityOfCollision`, `Chan1997`, `Alfriend1999`, `Alfriend1999Max`, `Laas2015`, `Alfano2005`, `Patera2005`, Hipparchus field integrators (`FieldTrapezoidIntegrator`, `FieldSimpsonIntegrator`, `FieldRombergIntegrator`, `FieldMidPointIntegrator`), `Erf.erf(T)` (`src/collision/field.rs`, `src/math/special.rs`, `src/math/fast.rs`, `src/math/field_lu.rs`).
- **Verification (release)**:
  - `FieldCollisionParity`: **763,200 values** across all 9 `FieldKind`s, **0 differ** (`ALL BIT-IDENTICAL`).
  - `check-small-errors.sh FieldCollision`: **18/18 CAUGHT**.
  - Upstream findings `NEW-1`..`NEW-6` documented in `docs/UPSTREAM-FINDINGS.md` and reproduced in `UpstreamFindings.java`.

### Piece 2 — Field LOF, Encounter Frames, `FieldStateCovariance`, `FieldShortTermEncounter2DDefinition`
- **Commits**:
  - `ef1536c` (`Port field LOF, encounter frames, FieldStateCovariance, and FieldShortTermEncounter2DDefinition`)
  - `2d6f13b` (`Tighten FieldEncounter deliberate-error check mutations`)
- **Ported**: `FieldTransform` / `FieldKinematicTransform` / `FieldStaticTransform` and field `LOFType` (`src/lof/field.rs`), `DefaultEncounterLOF`, `ValsecchiEncounterFrame`, `FieldStateCovariance` type/frame conversions, `FieldShortTermEncounter2DDefinition` (including `toEncounter()`), probability from encounters and CDMs (`src/collision/field/encounter.rs`).
- **Verification (release)**:
  - `FieldEncounterParity`: **2,152,800 values** across all 9 `FieldKind`s, **0 differ** (`ALL BIT-IDENTICAL`).
  - `check-small-errors.sh FieldEncounter`: **21/21 CAUGHT**.
  - Upstream findings `NEW-7`..`NEW-8` documented in `docs/UPSTREAM-FINDINGS.md` and reproduced in `UpstreamFindings.java`.
- **Note**: Piece 1 & 2 files and `FieldTransform` left untouched (repairs for Piece 2 and `FieldTransform` convergence happen when branches join).

### Piece 3 — Relative Motion (CW & YA Equations, Matrices, Providers, Rendezvous) with Derivatives
- **Commit**: `d29d4de` (`Port Clohessy-Wiltshire and Yamanaka-Ankersen relative motion with derivatives`)
- **Ported**: `FieldQr` (Hipparchus `FieldQRDecomposition`), `FieldClohessyWiltshire{Equations,Matrices,Provider,RendezVous}`, `FieldYamanakaAnkersen{Equations,Matrices,Provider,RendezVous}`, `FieldAbstractRelativeProvider` (`src/relative/field.rs`, `src/ffi/field_relative.rs`, `bridge/src/org/orekit/rust/FieldRelativeMotionParity.java`).
- **Verification**:
  - `FieldRelativeMotionParity` (quick): **950,400 values** across all 9 `FieldKind`s, **0 differ** (`ALL BIT-IDENTICAL`).
  - `cargo test`: 204 passed, 0 failed; `cargo clippy --all-targets`: 0 warnings in new/modified files.
  - `check-small-errors.sh FieldRelativeMotion` (18 cases): running on VM (9/18 CAUGHT so far, 0 missed); skipping Piece 3 release build here as requested.

## In Progress — Piece 4: Field Relative Maneuvers, Forced Paths & Natural Circumnavigation

- **Written (unwired / uncompiled / untested until Piece 3 `check-small-errors.sh` exits)**:
  - `src/relative/field_maneuver.rs`: `FieldRelativeManeuver`, `FieldRelativeProviderKind`, `FieldCircularMotion`, `FieldLinearMotion`, `FieldTearDropMotion`, `FieldCustomMotion`, `waypoints_in_lof`, `FieldNaturalCircumnavigation` (`cw` copying `NEW-9`, `coelliptic`), `forced_maneuvers`, `convert_to_impulse_maneuver`, `FieldInertialImpulse`, plus unit test.
  - `src/ffi/field_relative_maneuver.rs`: C FFI for all 4 sections returning all stored metadata (exact `i64` dates `[sec, attos]`, field shifts, `mu`, orbit types/angles/elements/PV, LOF codes, frame IDs, `isp`, `vExhaust`, statuses).
  - `bridge/src/org/orekit/rust/FieldRelativeManeuverParity.java`: bit-identical comparison across all 9 `FieldKind`s covering hyperbolic targets, exactly circular targets, signed zeros (`+0.0`/`-0.0`), equal dates, refused inputs, and all stored fields.
  - `docs/UPSTREAM-FINDINGS.md` & `bridge/src/org/orekit/rust/UpstreamFindings.java`: added `NEW-9` (`FieldCWNaturalCircumnavigation` drops inclination derivative at `inclination == 0.0`).
- **Not yet done**:
  1. Wait for Piece 3 `check-small-errors.sh` (9/18 done) to finish and record final count here.
  2. Wire `pub mod field_maneuver;` in `src/relative/mod.rs`, `mod field_relative_maneuver;` in `src/ffi.rs`, and bump ABI `60 -> 61` in `src/ffi.rs` and `bridge/src/org/orekit/rust/Native.java`.
  3. Build & run `tools/quick.sh FieldRelativeManeuverParity`, `tools/java.sh UpstreamFindings fieldRelativeManeuver`, `tools/cargo.sh test`, `tools/cargo.sh clippy --all-targets`, and fix any compile/parity issues.
  4. Update `README.md`, `tools/coverage.py`, and `tools/check-small-errors.sh` (`FieldRelativeManeuver`).
  5. Run `tools/check-small-errors.sh FieldRelativeManeuver` (and release build + release `FieldRelativeManeuverParity` if quota permits, pushing before every long run).
