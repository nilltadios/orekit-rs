#!/usr/bin/env bash
# Builds the Rust library and the Java bridge (memory-capped).
# Portable by default. OREKIT_RS_CPU=x86-64-v3 (or native, ...) tunes for one CPU level;
# tuned builds go to target/<level> and must give the same bits (tools/check-arch.sh).
# OREKIT_RS_PROFILE=quick (set by tools/quick.sh) builds the slower library that is ready in seconds.
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
. tools/lock.sh
# quick builds need about 1 GB, so two may run; a full build runs alone
if [ "${OREKIT_RS_PROFILE:-}" = quick ]; then BUILD_GB=2; lock build; else lock build all; fi
dir=target
if [ -n "${OREKIT_RS_CPU:-}" ]; then export RUSTFLAGS="-C target-cpu=$OREKIT_RS_CPU ${OREKIT_RS_FLAGS:-}"; dir=target/$OREKIT_RS_CPU; fi
capped cargo build --profile "${OREKIT_RS_PROFILE:-release}" -j 4 --target-dir "$dir" "$@"
[ -n "${SKIP_JAVA:-}" ] && exit 0
rm -rf bridge/out && mkdir -p bridge/out
javac -d bridge/out -cp "$OREKIT_CP" $(find bridge/src -name '*.java')
