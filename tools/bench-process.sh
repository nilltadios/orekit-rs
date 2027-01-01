#!/usr/bin/env bash
# Whole-process time, CPU and peak memory of the same tasks in Orekit, in Java through the bridge, and in Rust alone.
# Usage: tools/bench-process.sh [satellites in the TLE task] [satellites in the numerical task]
# Runs one process at a time so that they do not disturb each other; about a minute. TURNED=true begins with the last task.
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
limited=" -Xmx96m"
cores=$(nproc 2>/dev/null || echo 8)
for threads in 1 $((cores < 8 ? cores : 8)); do
  echo "== $threads thread(s)"
  base="-Dthreads=$threads -XX:ActiveProcessorCount=$threads"
  # label, further options of Java, command; with TURNED=true from the last to the first
  tasks=(
    "TLE to ITRF: Orekit||tools/java.sh ProcessBench tles-orekit $work/tles"
    "TLE to ITRF: Orekit, 96 MB heap|$limited|tools/java.sh ProcessBench tles-orekit $work/tles"
    "TLE to ITRF: Java with bridge||tools/java.sh ProcessBench tles-bridge $work/tles"
    "TLE to ITRF: Rust alone||target/release/examples/catalogue $OREKIT_DATA $work/tles $threads"
    "Gravity 36x36: Orekit||tools/java.sh ProcessBench orbits-orekit ${2:-128}"
    "Gravity 36x36: Java with bridge||tools/java.sh ProcessBench orbits-bridge ${2:-128}"
    "Same with matrices: Orekit||tools/java.sh ProcessBench partials-orekit ${2:-128}"
    "Same with matrices: Orekit, 96 MB heap|$limited|tools/java.sh ProcessBench partials-orekit ${2:-128}"
    "Same with matrices: with bridge||tools/java.sh ProcessBench partials-bridge ${2:-128}"
  )
  for ((i = 0; i < ${#tasks[@]}; i++)); do
    IFS='|' read -r label options command <<< "${tasks[$([ "${TURNED:-}" = true ] && echo $((${#tasks[@]} - 1 - i)) || echo $i)]}"
    [[ $command == target/* && ! -x ${command%% *} ]] && { echo "$label: not built (tools/cargo.sh build --release --example catalogue)"; continue; }
    JAVA_OPTS="$base$options" measure "$label" $command
  done
done
