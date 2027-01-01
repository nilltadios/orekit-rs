#!/usr/bin/env bash
# Runs a bridge class against the built library: tools/java.sh MathParity [args] [seed=N] ; OREKIT_RS_FILE names another library
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
# tools/parity.sh takes the lock once for all its tests
[ -n "${OREKIT_RS_LOCKED:-}" ] || { . tools/lock.sh; lock java; }
main=$1; shift
# seed=N gives a comparison other random numbers than its usual ones
seed=() rest=()
for a in "$@"; do if [[ $a == seed=* ]]; then seed=(-Dorekit.seed="${a#seed=}"); else rest+=("$a"); fi; done
# -Xmx does not limit what the Rust code takes, and a mistake there once used up all memory of the machine: so 4 GB for both, or as many as
# JAVA_GB says, and more ends the run with exit 137. macOS has no such limit for a process, and a container may not either, so there something looks every second.
cap=() gb=${JAVA_GB:-4}
if systemd-run --user --scope --quiet true >/dev/null 2>&1; then cap=(systemd-run --user --scope --quiet -p "MemoryMax=${gb}G" -p MemorySwapMax=0 -p OOMPolicy=kill)
else (while sleep 1 && size=$(ps -o rss= -p $$); do if [ "$size" -gt $((gb * 1048576)) ]; then kill -9 $$; fi; done) >/dev/null 2>&1 8>&- 9>&- & fi
# With JAVA_LIMIT, a run that takes longer than so many seconds, not counting the wait for its turn, ends with exit 137 too.
if [ -n "${JAVA_LIMIT:-}" ]; then (for ((i = 0; i < JAVA_LIMIT; i++)); do sleep 1; kill -0 $$ || exit; done; kill -9 $$) >/dev/null 2>&1 8>&- 9>&- & fi
# Errors keep their stack traces, by which some comparisons know them: Java leaves them out once it has thrown many.
exec ${cap[@]+"${cap[@]}"} java ${JAVA_OPTS:--Xmx2g} -XX:-OmitStackTraceInFastThrow --enable-native-access=ALL-UNNAMED -Dorekit.rs.lib="${OREKIT_RS_FILE:-$PWD/target/${OREKIT_RS_CPU:+$OREKIT_RS_CPU/}${OREKIT_RS_PROFILE:-release}/$OREKIT_RS_LIB}" \
  -Dorekit.data="$OREKIT_DATA" -Dorekit.repo="$OREKIT_REPO" ${seed[@]+"${seed[@]}"} -cp "bridge/out:$OREKIT_CP" "org.orekit.rust.$main" ${rest[@]+"${rest[@]}"}
