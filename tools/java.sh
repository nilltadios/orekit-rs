#!/usr/bin/env bash
# Runs a bridge class against the built library: tools/java.sh MathParity [args]
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
main=$1; shift
exec java ${JAVA_OPTS:--Xmx2g} --enable-native-access=ALL-UNNAMED -Dorekit.rs.lib="$PWD/target/${OREKIT_RS_CPU:+$OREKIT_RS_CPU/}release/liborekit_rs.so" \
  -Dorekit.data="$OREKIT_DATA" -Dorekit.repo="$OREKIT_REPO" -cp "bridge/out:$OREKIT_CP" "org.orekit.rust.$main" "$@"
