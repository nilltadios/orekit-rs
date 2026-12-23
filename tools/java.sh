#!/usr/bin/env bash
# Runs a bridge class against the built library: tools/java.sh MathParity [args]
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
# tools/parity.sh takes the lock once for all its tests
[ -n "${OREKIT_RS_LOCKED:-}" ] || { . tools/lock.sh; lock java; }
main=$1; shift
exec java ${JAVA_OPTS:--Xmx2g} --enable-native-access=ALL-UNNAMED -Dorekit.rs.lib="$PWD/target/${OREKIT_RS_CPU:+$OREKIT_RS_CPU/}${OREKIT_RS_PROFILE:-release}/liborekit_rs.so" \
  -Dorekit.data="$OREKIT_DATA" -Dorekit.repo="$OREKIT_REPO" -cp "bridge/out:$OREKIT_CP" "org.orekit.rust.$main" "$@"
