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

### Piece 4 — Relative Maneuvers, Forced Paths & Natural Circumnavigation with Derivatives
- **Branch**: `relative-maneuvers`, which joins the draft `1c3626a`, the repairs of piece 3 (`48a7795`) and those of piece 2 (`collision-repairs`).
- **Ported**: `FieldRelativeManeuver` with its two theories, `FieldCircularMotion`, `FieldLinearMotion`, `FieldTearDropMotion`, `FieldCustomMotion`, `FieldRelativeManeuverComputer`, `FieldCWNaturalCircumnavigation`, `FieldCoEllipticNaturalCircumnavigation` (`src/relative/field_maneuver.rs`, `src/ffi/field_relative_maneuver.rs`, `bridge/src/org/orekit/rust/FieldRelativeManeuverParity.java`).
- **Left out**: maneuvers triggered by events of a propagation. They are applied to a given orbit of the target.
- **Verification**: `FieldRelativeManeuverParity`, and `check-small-errors.sh FieldRelativeManeuver`.
- **Finding**: `NEW-11`, called `NEW-9` in the draft.
