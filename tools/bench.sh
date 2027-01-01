#!/usr/bin/env bash
# Times everything several times with nothing else running: all *Bench programs, those comparisons that print timings, and whole processes, for about three hours.
# tools/bench.sh [rounds, usually 6] : in every second round Rust comes before Orekit. Goes on where it stopped (target/bench/<commit>); ONLY='Tle|Mean' takes only programs whose name fits.
# tools/bench_table.py target/bench/<commit> then prints the median of each number with the smallest and the largest. Needs the full build (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
rounds=${1:-6}
unset OREKIT_RS_PROFILE  # the full build, unless PROFILE names another one
[ -n "${PROFILE:-}" ] && export OREKIT_RS_PROFILE=$PROFILE
out=${OUT:-target/bench/$(git rev-parse --short=8 HEAD)}; mkdir -p "$out"
[ -f "target/${OREKIT_RS_PROFILE:-release}/liborekit_rs.so" ] || { echo "no ${OREKIT_RS_PROFILE:-full} build" >&2; exit 1; }
. tools/lock.sh; lock build all; lock java all
export OREKIT_RS_LOCKED=1 JAVA_GB=${JAVA_GB:-12}
{ date -u; git rev-parse HEAD; echo "build: ${OREKIT_RS_PROFILE:-full (release)}"; (lscpu | grep -E 'Model name|^CPU\(s\)|Thread|L[23]'; free -h | head -2; uname -srm) 2>/dev/null; java -version 2>&1 | grep -v Picked; } > "$out/machine.txt"
# comparisons that print how long both take, by default with their usual cases
timed=$(grep -lE 'nanoTime|EnvironmentCheck\.speed|[^a-z]speed\(' bridge/src/org/orekit/rust/*Parity.java | xargs basename -s .java -a | grep -vE '^(Ntrip|Propagator|Guidance|Event|FreeMotion)Parity')
benches=$(basename -s .java -a bridge/src/org/orekit/rust/*Bench.java | grep -v ProcessBench)
failed=0
for ((round = 1; round <= rounds; round++)); do
  turned=$([ $((round % 2)) = 0 ] && echo true || echo false)
  for name in $benches $timed ${WHOLE-whole}; do
    [[ $name =~ ${ONLY:-.} ]] || continue
    log=$out/$name.$round
    [ -f "$log" ] && continue
    if [ "$name" = whole ]; then TURNED=$turned tools/bench-process.sh > "$log.now" 2>&1
    else JAVA_OPTS="-Xmx3g -Dturned=$turned" tools/java.sh "$name" > "$log.now" 2>&1; fi
    if [ $? = 0 ]; then mv "$log.now" "$log"; else echo "FAILED $name, round $round: $(tail -1 "$log.now")"; failed=1; fi
  done
  echo "$(date +%H:%M) round $round of $rounds"
done
exit $failed
