#!/usr/bin/env bash
# Builds for each x86-64 level this CPU can run and checks that all of them match Java bit for bit.
set -euo pipefail
cd "$(dirname "$0")/.."
flags=$(grep -m1 '^flags' /proc/cpuinfo)
for cpu in x86-64 x86-64-v2 x86-64-v3 x86-64-v4; do
  case $cpu in x86-64-v4) need=avx512f;; x86-64-v3) need=avx2;; x86-64-v2) need=sse4_2;; *) need=sse2;; esac
  [[ " $flags " == *" $need "* ]] || { echo "SKIP $cpu: this CPU has no $need"; continue; }
  export OREKIT_RS_CPU=$cpu
  SKIP_JAVA=1 tools/build.sh >/dev/null 2>&1   # builds stay sequential to limit memory
  levels="${levels:-} $cpu"
done
unset OREKIT_RS_CPU; tools/build.sh >/dev/null 2>&1
rc=0; for cpu in $levels; do OREKIT_RS_CPU=$cpu tools/parity.sh || rc=1; done
exit $rc
