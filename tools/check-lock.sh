#!/usr/bin/env bash
# Checks tools/lock.sh in a few seconds, with locks of its own: how many of five runs overlap for quick builds, Java, and what needs to be alone.
set -uo pipefail
cd "$(dirname "$0")/.."
dir=$(mktemp -d); trap 'rm -rf "$dir"' EXIT
export XDG_RUNTIME_DIR=$dir
run() { bash -euo pipefail -c '. tools/lock.sh; lock "$@" 2>/dev/null; echo +1 >> "$XDG_RUNTIME_DIR/log"; sleep 0.4; echo -1 >> "$XDG_RUNTIME_DIR/log"' _ "$@"; }
most() { awk '{n += $1; if (n > m) m = n} END {print m " " NR}' "$dir/log"; }
bad=0
check() { # what, expected number at once, then one lock request per argument
  local what=$1 want=$2; shift 2; : > "$dir/log"
  for request in "$@"; do run $request & done; wait
  if [ "$(most)" = "$want $((2 * $#))" ]; then echo "PASS $what: $want at once"; else echo "FAIL $what: $(most), expected $want $((2 * $#))"; bad=1; fi
}
two=1; [ "$(uname)" = Linux ] && two=2
check "quick builds" $two build build build build build
check "Java runs" $two java java java java java
check "scripts that need Java alone" 1 "java all" "java all" "java all"
check "full builds" 1 "build all" "build all" "build all"
exit $bad
