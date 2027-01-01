#!/usr/bin/env bash
# Builds for each x86-64 level this CPU can run and checks that all of them match the recorded answers of Orekit bit for bit.
# Levels below v3 are built without the AVX2 copies of the hot loops, as on a CPU that lacks AVX2.
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/lock.sh; lock build all
flags=$(grep -m1 '^flags' /proc/cpuinfo)
rc=0
for cpu in x86-64 x86-64-v2 x86-64-v3 x86-64-v4; do
  extra=
  case $cpu in x86-64-v4) need=avx512f;; x86-64-v3) need=avx2;; x86-64-v2) need=sse4_2; extra='--cfg orekit_rs_portable';; *) need=sse2; extra='--cfg orekit_rs_portable';; esac
  [[ " $flags " == *" $need "* ]] || { echo "SKIP $cpu: this CPU has no $need"; continue; }
  # builds stay sequential to limit memory
  if RUSTFLAGS="-C target-cpu=$cpu $extra" capped cargo test --profile quick --test replay -j 2 --target-dir "target/$cpu"; then echo "PASS $cpu"; else echo "FAIL $cpu"; rc=1; fi
done
exit $rc
