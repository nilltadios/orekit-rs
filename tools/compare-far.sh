#!/usr/bin/env bash
# Every comparison with Java far beyond the usual number of cases, on all cores, for hours: tools/compare-far.sh [usual] [seeds] [long] (without names all three)
#   usual  each once, as tools/parity.sh runs it        seeds  each again with the seeds in SEEDS, usual number of cases        long  the runs in tools/compare-far.txt
# Goes on where it stopped: what has ended for the same code (src, bridge and the two Cargo files) is not run again, with AGAIN=1 only what has not passed.
# Logs and results.tsv are in target/far/<code>. tools/compare_far_table.py makes a table of them. Exit 0 only if everything has passed.
# ONLY='Propagator|Dsst' takes only comparisons whose name fits, WORKERS says how many run at once (the usual number is that of the cores, 1 GB of heap each).
# The longest runs come first, by what they took before. With FAR_TIME=7000 none is begun that would not end within so many seconds from the start, so that nothing is lost where
# the machine or a limit ends the script; then call it again.
# KEEP='target/far/<code> ...' takes what has passed there, with an earlier version, as done. Without it, call the script again for the comparisons that the changes since then can touch.
# A run that is ended because it takes more than FAR_GB (3) is made again at the end, alone and with more memory.
set -uo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=${OREKIT_RS_PROFILE:-quick}
[ -z "${FAR_TIME:-}" ] || export FAR_END=$((EPOCHSECONDS + FAR_TIME))
SEEDS=${SEEDS:-101 102 103} workers=${WORKERS:-$(nproc)}
[ -z "$(git status --porcelain src bridge Cargo.toml Cargo.lock)" ] || { echo "src/ or bridge/ has uncommitted changes" >&2; exit 2; }
code=$(git rev-parse HEAD:src HEAD:bridge HEAD:Cargo.toml HEAD:Cargo.lock | sha1sum | cut -c1-12)
export FAR=$PWD/target/far/$code COMMIT; COMMIT=$(git rev-parse --short=8 HEAD)
mkdir -p "$FAR"; [ -s "$FAR/results.tsv" ] || printf 'commit\tstate\tseconds\tlog\trun\n' > "$FAR/results.tsv"
for folder in ${KEEP:-}; do [ -r "$folder/results.tsv" ] || { echo "no results in $folder" >&2; exit 2; }; done
exec 7>"$FAR/lock"; flock -n 7 || { echo "already running" >&2; exit 2; }
# another build in this folder would change the library under the runs
if [ "$(cat target/far/built 2>/dev/null)" != "$code $OREKIT_RS_PROFILE $(sha1sum < "target/$OREKIT_RS_PROFILE/liborekit_rs.so" 2>/dev/null)" ]; then
  tools/build.sh --lib || exit 2
  echo "$code $OREKIT_RS_PROFILE $(sha1sum < "target/$OREKIT_RS_PROFILE/liborekit_rs.so")" > target/far/built
fi
export LIBRARY; LIBRARY=$(sha1sum < "target/$OREKIT_RS_PROFILE/liborekit_rs.so")
[ -n "${OREKIT_RS_LOCKED:-}" ] || { . tools/lock.sh; lock java all; }
export OREKIT_RS_LOCKED=1

# what each run took the last time, with any seed and in any version of the code
awk -F'\t' 'FNR > 1 && $2 == "PASS" { sub(/ seed=[0-9]+/, "", $5); took[$5] = $3 } END { for (i in took) print i "\t" took[i] }' target/far/*/results.tsv > "$FAR/times"
took() { awk -F'\t' -v run="$(sed 's/ seed=[0-9]*//' <<<"$1")" '$1 == run { t = $2 } END { print t == "" ? 2400 : t }' "$FAR/times"; }
export -f took

# These take hours, so each kind of propagator has its own run. It has the same random numbers as among all kinds.
split() {
  awk '/^Propagator(Event|Matrices|Data)Parity( [0-9]+ [0-9]+)?( seed=[0-9]+)?$/ { seed = $NF ~ /^seed=/ ? " " $NF : ""; cases = $2 ~ /^[0-9]+$/ ? $2 " " $3 : "3000 0";
    n = split("KEPLER,BROUWER ECKSTEIN,TLE NAVIGATION,SBAS GLONASS,INTELSAT NUMERICAL MEAN STORED,ADAPTED FREE,INTEGRATED", kinds, " ");
    for (k = 1; k <= n; k++) print $1, cases, kinds[k] seed; next } { print }'
}

plan() {
  local names; names=$(basename -s .java -a bridge/src/org/orekit/rust/*Parity.java)
  for part in "$@"; do
    case $part in
      usual) echo "$names" ;;
      seeds) for s in $SEEDS; do sed "s/$/ seed=$s/" <<<"$names"; done ;;
      long) grep -v '^ *\(#\|$\)' tools/compare-far.txt ;;
      *) echo "usual, seeds or long, not $part" >&2; exit 2 ;;
    esac
  done | split | grep -E "^[A-Za-z]*(${ONLY:-.*})[A-Za-z]*( |$)"
}

one() { # the line of the plan; JAVA_GB and JAVA_OPTS say how much memory
  local line=$1 log status start=$SECONDS state
  if [ -n "${FAR_END:-}" ] && [ $((EPOCHSECONDS + $(took "$line") * 5 / 4)) -gt "$FAR_END" ]; then echo "later: $line"; return 0; fi
  log=$FAR/$(tr -c 'A-Za-z0-9=.\n-' _ <<<"$line").log
  if [[ $line =~ ^Data(|Places|Set)Parity ]]; then export JAVA_OPTS=${JAVA_OPTS/-Xmx1g/-Xmx3g} JAVA_GB=5; fi  # damaged .Z files make Orekit ask for a gigabyte
  eval "tools/java.sh $line" > "$log.now" 2>&1; status=$?
  [ "$LIBRARY" = "$(sha1sum < "target/$OREKIT_RS_PROFILE/liborekit_rs.so")" ] || { echo "the library has changed under $line" >&2; return 255; }
  mv "$log.now" "$log"
  case $status in
    0) state=PASS; grep -q '^ALL .*IDENTICAL' "$log" || state=UNCLEAR ;;
    130|143) return 255 ;;  # stopped from outside: not a result
    137) state=ENDED ;;  # too much memory, or longer than JAVA_LIMIT
    1) state=FAIL; if grep -q 'OutOfMemoryError' "$log" && ! grep -q '^FAIL' "$log"; then state=ENDED; fi ;;  # Java's own limit says nothing of the results
    *) state=CRASH ;;
  esac
  (flock 5; printf '%s\t%s\t%s\t%s\t%s\n' "$COMMIT" "$state" "$((SECONDS - start))" "$(basename "$log")" "$line" >> "$FAR/results.tsv") 5>"$FAR/results.lock"
  echo "$(date +%H:%M) $state $((SECONDS - start)) s $line"
}
export -f one

results() { # those of this version after what has passed in the earlier ones
  for folder in ${KEEP:-}; do awk -F'\t' '$2 == "PASS"' "$folder/results.tsv"; done
  cat "$FAR/results.tsv"
}

left() { # what is still to do: the last state of each line counts
  plan "$@" | awk -F'\t' -v again="${AGAIN:-}" 'NR == FNR { last[$5] = $2; next } !($0 in last) || last[$0] == "ENDED" || again != "" && last[$0] != "PASS"' <(results) - |
    while IFS= read -r line; do printf '%s\t%s\n' "$(took "$line")" "$line"; done | sort -t$'\t' -k1,1nr -s | cut -f2-
}
[ $# -gt 0 ] || set -- usual seeds long
plan "$@" > /dev/null || exit 2
run() { tr '\n' '\0' | JAVA_GB=${FAR_GB:-3} JAVA_OPTS="${JAVA_OPTS:--Xmx1g} -Dorekit.count=true" JAVA_LIMIT=${JAVA_LIMIT:-7200} xargs -0 -r -P"$1" -I{} bash -c 'one "$1"' _ {} 7>&-; }
# these write to the same folder, so that there is never more than one of them: one after the other, beside the others
files='^Data(|Places|Set)Parity'
left "$@" | grep -E "$files" | run 1 & beside=$!
left "$@" | grep -vE "$files" | run "$workers"; ended=$?
wait $beside; beside=$?
[ $ended -lt 124 ] && [ $beside -lt 124 ] || { echo "stopped; call it again to go on" >&2; exit 2; }
left "$@" | tr '\n' '\0' | JAVA_GB=10 JAVA_OPTS="-Xmx4g -Dorekit.count=true" JAVA_LIMIT=${JAVA_LIMIT:-14400} xargs -0 -r -P1 -I{} bash -c 'one "$1"' _ {} 7>&-
plan "$@" | awk -F'\t' 'NR == FNR { last[$5] = $2; next } { all++; if (last[$0] == "PASS") good++; else print (last[$0] == "" ? "NOT RUN" : last[$0]), $0 } END { printf "%d of %d runs have passed\n", good, all; exit good != all }' <(results) -
