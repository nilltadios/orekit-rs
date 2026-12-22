# CPU architectures

The code is plain Rust with 64-bit IEEE arithmetic: no assembly, no intrinsics, no fused multiply-add. The compiler may
not reorder or fuse the operations, so every CPU should give the same bits. On x86-64 the hot loops are compiled twice,
and the AVX2 copy is chosen at run time; elsewhere the portable copy is used.

| CPU | State |
|---|---|
| x86-64 (v1), v2, v3 | Every comparison with Java passes, 2026-12-22 (`tools/check-arch.sh`). v1 and v2 are built without the AVX2 copies, so the portable path is covered |
| x86-64-v4 (AVX-512) | Not tested; the development machine has none |
| ARM64 Linux, Apple M1 to M6 | Not compiled or tested. Nothing in the code is known to prevent it. The bridge would look for a `.dylib` on macOS through `-Dorekit.rs.lib` |
| NVIDIA, AMD, Apple GPU | No code; see `GPU.md` |

The unit test `widths_agree` (`cargo test`) also compares SGP4 in groups of 1, 4 and 8.

## Decisions for later

1. Whether to test ARM through an emulator or real hardware. The first needs a Rust target and QEMU installed.
2. Whether to add an AVX-512 copy. It would need a machine to test on.
3. Whether GPU results must match bits, or only agree within a stated error.
