# Optimal control in other frames

Started at 51c4381. The quick build passed ControlParity (25 comparisons) and ThreeBodyParity (8), both bit-identical. The 233 Rust tests passed.
The inventory is in PORTING.md. The rates and Hamiltonians at one state now include absolute coordinates.
Single shooting in turning frames depends on the propagation work on main. Multiple shooting and the Field interfaces are outside this change.

## Equations in a frame

Added the ordered terms, rates and both Hamiltonians, with ABI 145. The first 2,688-state comparison exposed signed zeros and refusal of a zero direction. After matching both, all states agreed, including 130 refusals.
The terms are given in addition order with no implicit central attraction. The Hamiltonian in the existing convention and that of the Orekit provider (F155) are both available. No new upstream finding.

The release build succeeded. ControlParity (26 checks), ThreeBodyParity (8) and FreeMotionParity (11) reported bit-identical results. The new comparisons covered 44,800 states (129 refusals) and 22,400 states (65 refusals) respectively in ControlParity and FreeMotionParity.
A second seed (27419) matched on 14,336 states, including 131 refusals. All 235 Rust tests passed. Clippy completed with 37 existing warnings.
All 21 deliberate errors in control/equations.rs compiled and gave different answers. For these rebuilds the quick profile used optimization level 0 and 256 code generation units.

Still open is single shooting in other frames, including the other integrators and boundary and search settings. It needs propagation in turning frames on main (OtherFramesParity.java).

## Single shooting in a frame

After the push of 0b7793c, fetched and merged main at 223e8db. It has OtherFramesParity and propagation in turning frames. The merge passed cargo check.
The first implementation of step 2 builds the Rust library. It shares the Newton search, includes all five integration methods, handles absolute boundaries in different frames and accepts a Cartesian check in Rust. The internal gradient replay is for the Newton correction only. The first Java comparisons are in progress. Verification, deliberate errors and documentation remain open.

The initial comparison found fixed-step builder refusals (NEW-1) and missing switch detectors in the standalone Java path comparison. The comparison now installs the same detectors as the Java search. The Rust side reproduces the refusal. The Java-only reproduction confirmed all five builders.
After those changes, all five methods agreed on 640 paths and 640 searches in frames, and another 640 paths and 640 searches without Kepler. Each path includes three samples. Rust tests passed (233 library, 5 other, 4 documentation), Clippy completed with 37 warnings outside the changed files. The extra boundary checks, deliberate errors and full release comparisons are still to be verified.
All 9 exact boundary checks and 20 searches with orbital boundaries also agreed.
