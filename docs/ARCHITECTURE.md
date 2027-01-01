# CPU architectures

The code is plain Rust with 64-bit IEEE arithmetic: no assembly, no intrinsics, no fused multiply-add. The compiler may
not reorder or fuse the operations, so every CPU should give the same bits. On x86-64 the hot loops are compiled twice,
and the AVX2 copy is chosen at run time; elsewhere the portable copy is used.

| CPU | State |
|---|---|
| x86-64 (v1), v2, v3 | Every comparison with Java passed, 2026-12-22, and `tools/check-arch.sh` plays the recorded ones. v1 and v2 are built without the AVX2 copies, so the portable path is covered |
| x86-64-v4 (AVX-512) | Not tested; the development machine has none |
| Apple M1 (ARM64, macOS) | Same bits as x86-64 in all 59 parts of `examples/fingerprint.rs`, 2026-12-22 (`tools/check-machine.sh`): functions, frames, every orbit model, passes, events, numerical propagation, CCSDS messages. The Java bridge was not run there: the Mac has Java 11, the bridge needs 22 or later |
| Apple M2 to M6, ARM64 Linux | Not tested. They run the same instructions as the M1, so the same bits are expected |
| NVIDIA, AMD, Apple GPU | No code; see `GPU.md` |

The sign of a NaN made by an invalid operation differs between x86 and ARM; the fingerprint treats all NaN as equal.

The unit test `widths_agree` (`cargo test`) also compares SGP4 in groups of 1, 4 and 8.

## Decisions for later

1. The recorded comparisons (`cargo test --profile quick --test replay`) need no Java, so they can run on the Mac too. That has not been done yet.
2. Whether to add an AVX-512 copy. It would need a machine to test on.
3. Whether GPU results must match bits, or only agree within a stated error.
