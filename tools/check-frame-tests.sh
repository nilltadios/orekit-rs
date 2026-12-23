#!/usr/bin/env bash
# Shows that the frame comparisons notice small errors: makes one at a time in the Rust code, runs the test, restores the
# file. Exit 0 only if every error is caught. Takes some minutes; needs a clean src/ and a built bridge (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'git checkout -q -- src; SKIP_JAVA=1 tools/build.sh >/dev/null 2>&1' EXIT
missed=0
try() { # test, file, text to replace (must occur once), new text
  OLD=$3 NEW=$4 uv run python - "$2" <<'PY' || { echo "CANNOT APPLY $2: $3"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! SKIP_JAVA=1 tools/build.sh >/dev/null 2>&1; then echo "NO BUILD $2: $4"; missed=1
  elif result=$(tools/java.sh "$1" 2>&1 | tail -1); [[ $result == *DIFFER ]]; then echo "CAUGHT $1, $result | $2: $4"
  else echo "MISSED $1, $result | $2: $4"; missed=1; fi
  git checkout -q -- "$2"
}
e=EarthFramesParity l=LofParity
try $e src/frames/conventions.rs "0.000063 *" "0.0000631 *"
try $e src/frames/conventions.rs "s(-0.00006) * sin2" "s(-0.0000601) * sin2"
try $e src/frames/equinox.rs "v: t * inverse" "v: t / JULIAN_CENTURY"
try $e src/frames/eop.rs "e.dd_epsilon]]); }
        let [v, d] = h.dual_at_zero();" "e.dd_epsilon]]); }
        let [v, d] = h.at_zero::<2>();"
try $e src/frames/realizations.rs "spin: Spin { rotation, rate: self.rate }" "spin: Spin { rotation, rate: -self.rate }"
try $e src/frames/eop_c04.rs "r * ARC_SECOND / JULIAN_DAY)" "r * (ARC_SECOND / JULIAN_DAY))"
try $l src/lof.rs "-self.d * (v * v)" "-self.d * v * v"
try $l src/lof.rs "{ linear_combination(a, b) }" "{ a[0] * b[0] + a[1] * b[1] }"
try $l src/lof.rs "Axes::Enu => [second, third, first]" "Axes::Enu => [second, third.opposite(), first]"
exit $missed
