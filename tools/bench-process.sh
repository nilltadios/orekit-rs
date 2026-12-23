#!/usr/bin/env bash
# Whole-process time, CPU and peak memory of the same tasks in Orekit, in Java through the bridge, and in Rust alone.
# Usage: tools/bench-process.sh [satellites in the TLE task] [satellites in the numerical task]
# Runs one process at a time so that they do not disturb each other; about a minute.
set -euo pipefail
cd "$(dirname "$0")/.."
unset OREKIT_RS_PROFILE  # always the full build
. tools/env.sh
work=$(mktemp -d)
trap 'gio trash "$work" 2>/dev/null || true' EXIT
JAVA_OPTS= tools/java.sh ProcessBench make-tles "$work/tles" "${1:-6000}"
measure() { # label, command...
  local label=$1; shift
  /usr/bin/time -o "$work/time" -f '%e %U %S %M' "$@" > "$work/out"
  read -r wall user sys rss < "$work/time"
  awk -v l="$label" -v w="$wall" -v u="$user" -v s="$sys" -v m="$rss" -v o="$(cat "$work/out")" \
    'BEGIN { printf "%-34s %6.2f s elapsed %7.2f s CPU %5.0f MB peak   %s\n", l, w, u + s, m / 1024, o }'
}
export JAVA_OPTS
for threads in 1 8; do
  echo "== $threads thread(s)"
  JAVA_OPTS="-Dthreads=$threads -XX:ActiveProcessorCount=$threads"
  measure "TLE to ITRF: Orekit" tools/java.sh ProcessBench tles-orekit "$work/tles"
  JAVA_OPTS="$JAVA_OPTS -Xmx96m" measure "TLE to ITRF: Orekit, 96 MB heap" tools/java.sh ProcessBench tles-orekit "$work/tles"
  measure "TLE to ITRF: Java with bridge" tools/java.sh ProcessBench tles-bridge "$work/tles"
  measure "TLE to ITRF: Rust alone" target/release/examples/catalogue "$OREKIT_DATA" "$work/tles" $threads
  measure "Gravity 36x36: Orekit" tools/java.sh ProcessBench orbits-orekit "${2:-128}"
  measure "Gravity 36x36: Java with bridge" tools/java.sh ProcessBench orbits-bridge "${2:-128}"
  measure "Same with matrices: Orekit" tools/java.sh ProcessBench partials-orekit "${2:-128}"
  JAVA_OPTS="$JAVA_OPTS -Xmx96m" measure "Same with matrices: Orekit, 96 MB heap" tools/java.sh ProcessBench partials-orekit "${2:-128}"
  measure "Same with matrices: with bridge" tools/java.sh ProcessBench partials-bridge "${2:-128}"
done
