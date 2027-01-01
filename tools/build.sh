#!/usr/bin/env bash
# Builds the Rust library and the Java bridge (memory-capped).
# Portable by default. OREKIT_RS_CPU=x86-64-v3 (or native, ...) tunes for one CPU level;
# tuned builds go to target/<level> and must give the same bits (tools/check-arch.sh).
# OREKIT_RS_PROFILE=quick (set by tools/quick.sh) builds the slower library that is ready in seconds.
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
. tools/lock.sh
# a full build needs 12 GB or more free (its peak was 11.3 GB with four jobs, the system not counted) and a quick one up to 5, so each runs alone; quick ones compile two parts of the library at once instead of four, which take the most memory
lock build all; jobs=4; if [ "${OREKIT_RS_PROFILE:-}" = quick ]; then jobs=2; else export BUILD_GB="${BUILD_GB:-14}"; fi
# without that much memory free, a full build would take it from all other programs: it does not begin, unless BUILD_GB says how much it may have
if [ "${OREKIT_RS_PROFILE:-}" != quick ] && [ -r /proc/meminfo ] && [ "$BUILD_GB" = 14 ]; then
  free=$(awk '/^MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo)
  if [ "$free" -lt 12 ]; then echo "a full build needs 12 GB of free memory, here are $free GB: use tools/quick.sh, or set BUILD_GB" >&2; exit 1; fi
fi
dir=target
if [ -n "${OREKIT_RS_CPU:-}" ]; then export RUSTFLAGS="-C target-cpu=$OREKIT_RS_CPU ${OREKIT_RS_FLAGS:-}"; dir=target/$OREKIT_RS_CPU; fi
capped cargo build --features bridge --profile "${OREKIT_RS_PROFILE:-release}" -j $jobs --target-dir "$dir" "$@"
[ -n "${SKIP_JAVA:-}" ] && exit 0
rm -rf bridge/out && mkdir -p bridge/out
javac -d bridge/out -cp "$OREKIT_CP" $(find bridge/src -name '*.java')
