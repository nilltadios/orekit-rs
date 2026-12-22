# CPU architectures

The code is plain Rust with 64-bit IEEE arithmetic: no assembly, no intrinsics, no fused multiply-add. The compiler may
not reorder or fuse the operations, so every CPU should give the same bits. On x86-64 the hot loops are compiled twice,
and the AVX2 copy is chosen at run time; elsewhere the portable copy is used.

| CPU | State |
|---|---|
| x86-64 (v1), v2, v3 | Math, time scales and rotations compared with Java on 2026-12-22; rerun `tools/check-arch.sh` after changes |
| x86-64-v4 (AVX-512) | Not tested; the development machine has none |
| ARM64 Linux, Apple M1 to M6 | Not compiled or tested. Nothing in the code is known to prevent it. The bridge would look for a `.dylib` on macOS through `-Dorekit.rs.lib` |
| NVIDIA, AMD, Apple GPU | No code; see `GPU.md` |

Forcing the portable copy on this machine is covered for SGP4 by the unit test `widths_agree` (`cargo test`), which
compares groups of 1, 4 and 8.

## Decisions for later

1. Whether to test ARM through an emulator or real hardware. The first needs a Rust target and QEMU installed.
2. Whether to add an AVX-512 copy. It would need a machine to test on.
3. Whether GPU results must match bits, or only agree within a stated error.
