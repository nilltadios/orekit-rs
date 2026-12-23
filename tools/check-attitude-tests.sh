#!/usr/bin/env bash
# Shows that the comparison of attitudes with rates notices small errors: makes one at a time in the Rust code, runs the test, restores
# the file. Exit 0 only if every error is caught. Takes some minutes; needs a clean src/ and a built bridge (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=quick
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'git checkout -q -- src; SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1' EXIT
missed=0
try() { # file, text to replace (must occur once), new text
  OLD=$2 NEW=$3 uv run python - "$1" <<'PY' || { echo "CANNOT APPLY $1: $2"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1; then echo "NO BUILD $1: $3"; missed=1
  elif result=$(tools/java.sh AttitudeParity 200 2>&1 | tail -1); [[ $result == *"VALUES DIFFER" ]]; then echo "CAUGHT $result | $1: $3"
  else echo "MISSED $result | $1: $3"; missed=1; fi
  git checkout -q -- "$1"
}
m=src/attitude/moving.rs
try $m "let jerk = Vector3::combine([-3.0 * p.dot(v) / r2," "let jerk = Vector3::combine([-3.0 * (p.dot(v) / r2),"
try $m "let second = (linear_combination(u, w) + v[0] * v[0]" "let second = (linear_combination(u, w) - v[0] * v[0]"
try $m "(k..6).fold(0.0, |sum, i| sum + y[i] * v[i]) / (diagonal[k] * v[k])" "(k..6).fold(0.0, |sum, i| sum + y[i] * v[i]) / diagonal[k] / v[k]"
try $m "from_earth.rate.cross(v)]" "earth.rate.cross(v)]"
try $m "Vector3::PLUS_K.cross(phasing).normalize()" "Vector3::PLUS_K.cross(phasing.normalize())"
try $m "p.cross(velocity).scale(1.0 / p.dot(p))" "p.cross(velocity).scale(1.0 / p.norm_sq())"
try $m "axis.scale(rate / axis.norm())" "axis.normalize().scale(rate)"
try $m "Self::North => ground(|sp, cp, sl, cl| [-(cl * sp)," "Self::North => ground(|sp, cp, sl, cl| [(cl * sp),"
try src/lof.rs "Second::vector(v, a, keplerian_jerk(p, v, a))" "Second::vector(v, a, Vector3::ZERO)"
try src/math/second.rs "dd: (self.dd - 2.0 * d * d) / twice" "dd: self.dd / twice - d * d / v"
try src/geodetic.rs "[r * cl, r * sl, sp * (n * (g * g))]" "[r * cl, r * sl, sp * (n * g * g)]"
exit $missed
