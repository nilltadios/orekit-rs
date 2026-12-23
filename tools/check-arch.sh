#!/usr/bin/env bash
# Builds for each x86-64 level this CPU can run and checks that all of them match Java bit for bit.
# Levels below v3 are built without the AVX2 copies of the hot loops, as on a CPU that lacks AVX2.
set -euo pipefail
cd "$(dirname "$0")/.."
unset OREKIT_RS_PROFILE  # always the full build
flags=$(rg -m1 '^flags' /proc/cpuinfo)
levels=()
for cpu in x86-64 x86-64-v2 x86-64-v3 x86-64-v4; do
  extra=
  case $cpu in x86-64-v4) need=avx512f;; x86-64-v3) need=avx2;; x86-64-v2) need=sse4_2; extra='--cfg orekit_rs_portable';; *) need=sse2; extra='--cfg orekit_rs_portable';; esac
  [[ " $flags " == *" $need "* ]] || { echo "SKIP $cpu: this CPU has no $need"; continue; }
  # builds stay sequential to limit memory
  OREKIT_RS_CPU=$cpu OREKIT_RS_FLAGS=$extra SKIP_JAVA=1 tools/build.sh 2>&1 | rg -A8 '^(error|warning)' || true
  levels+=("$cpu")
done
tools/build.sh 2>&1 | rg -A8 '^(error|warning)' || true
rc=0
for cpu in "${levels[@]}"; do OREKIT_RS_CPU=$cpu tools/parity.sh || rc=1; done
exit $rc
