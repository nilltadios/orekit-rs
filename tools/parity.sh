#!/usr/bin/env bash
# Runs every Java comparison (four at a time) against the current build; exit 0 only if all match.
set -uo pipefail
cd "$(dirname "$0")/.."
. tools/lock.sh; lock java all
export OREKIT_RS_LOCKED=1
export JAVA_OPTS=${JAVA_OPTS:--Xmx1g}
one() {
  # damaged .Z files make Orekit ask for a gigabyte
  [[ $1 == Data* ]] && export JAVA_OPTS=${JAVA_OPTS/-Xmx1g/-Xmx3g} JAVA_GB=5
  if out=$(tools/java.sh "$1" 2>&1); then echo "PASS ${OREKIT_RS_CPU:-portable}${OREKIT_RS_PROFILE:+ $OREKIT_RS_PROFILE build} $1: $(tail -1 <<<"$out")"
  else echo "FAIL ${OREKIT_RS_CPU:-portable}${OREKIT_RS_PROFILE:+ $OREKIT_RS_PROFILE build} $1"; echo "$out" | rg -v '^PASS' | head -20; exit 1; fi
}
export -f one
basename -s .java -a bridge/src/org/orekit/rust/*Parity.java | xargs -P4 -I{} bash -c 'one {}'
