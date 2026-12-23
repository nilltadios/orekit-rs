#!/usr/bin/env bash
# For working on the code: a quick rebuild, then the named comparisons with Java: tools/quick.sh OrbitParity TidesParity
# Same bits as the full build, but a slower library: not for timings. Without names it only builds.
set -euo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=quick
tools/build.sh --lib
rc=0
for name in "$@"; do tools/java.sh "$name" || rc=1; done
exit $rc
