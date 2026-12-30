#!/usr/bin/env bash
# Shows that the comparisons of events notice small errors: makes one at a time in the Rust code, runs a test on the
# detectors it concerns, restores the file. Exit 0 only if every error is caught. Takes some minutes; needs a clean src/ and
# a built bridge (tools/build.sh). With an argument, only the errors in files or tests whose names contain it.
set -uo pipefail
cd "$(dirname "$0")/.."
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'git checkout -q -- src; SKIP_JAVA=1 tools/build.sh >/dev/null 2>&1' EXIT
missed=0 only=${1:-}
try() { # file, text to replace (must occur once), new text, test and arguments
  [[ "$1 ${*:4}" == *$only* ]] || return 0
  local file=$1; export OLD=$2 NEW=$3; shift 3
  uv run python - "$file" <<'PY' || { echo "CANNOT APPLY $file: $OLD"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! SKIP_JAVA=1 tools/build.sh >/dev/null 2>&1; then echo "NO BUILD $file: $NEW"; missed=1
  elif result=$(tools/java.sh "$@" 2>&1 | tail -1); [[ $result == *DIFFER ]]; then echo "CAUGHT $*, $result | $file: $NEW"
  else echo "MISSED $*, $result | $file: $NEW"; missed=1; fi
  git checkout -q -- "$file"
}
e="EventParity 200" n="NumericalEventParity 2000" m=src/events/measures.rs
try $m "a.separation - a.earth + a.sun }" "a.separation - (a.earth - a.sun) }" $e eclipse
try $m "(s.here() - o).angle(b - o)" "(s.here() - o).normalize().angle(b - o)" $e "angular separation"
try $m "dot(normal.normalize())" "dot(*normal) / normal.norm()" $e plane
try src/refraction.rs "to_radians(factor * (1.02 / tan(to_radians(e + 10.3 / (e + 5.11))) / 60.0))" "factor * to_radians(1.02 / tan(to_radians(e + 10.3 / (e + 5.11))) / 60.0)" $e elevation
try $m "const DOUBT: f64 = 1.0e-6" "const DOUBT: f64 = 0.0" $e latitude,longitude,altitude,node
try src/geodetic.rs "let cc = cn * g;" "let cc = cn * (g * (1.0 + 4.0e-16));" $e "highest latitude"
try src/math/sphere.rs "low + width" "low + width * (1.0 + 1.0e-12)" $e "field of view,ground field"
try $m "Self::Ellipse { shape, margin } => shape.offset(sight, margin + radius.abs() + 0.01) + radius - margin," "Self::Ellipse { shape, margin } => shape.offset(sight, margin + radius.abs() + 0.01) + (radius - margin)," $e "field of view,ground field"
try src/events/ellipse.rs "if crude > far { return crude; }" "" $e "field of view,ground field"
try src/events/live.rs "Same if up && g <= 0.0 => Positive" "Same if up && g < -1.0e-6 => Positive" $e "one direction"
try src/events/live.rs "if up >= down { fast::max(a, b) } else { fast::min(a, b) }" "if up <= down { fast::max(a, b) } else { fast::min(a, b) }" $e "later or earlier"
try src/events/live.rs "fast::normalize_angle(raw, linear) - self.target" "fast::normalize_angle(raw - self.target, linear - self.target)" $e "position angle"
try src/propagation/events.rs "(x <= 0.5 * d)" "(x <= 0.6 * d)" $e "date,node"
try src/events/watching.rs "live[k].value(&View { frozen, ..view })
    }" "live[k].value(&View { frozen: false, ..view })
    }" $n
try src/propagation/events.rs "if let Some((t, g, _)) = self.last && t == at.0" "if let Some((t, g, _)) = self.last && (t == at.0 || t.since(at.0).abs() < 1.0e-6)" $n
try src/events/watching.rs "self.live { l.restart(self.end >= t); }" "self.live { let _ = (l, t); }" NumericalEventParity 8000 5
exit $missed
