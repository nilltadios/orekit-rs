#!/usr/bin/env bash
# Shows that the comparisons of attitudes with rates and of measurements notice small errors: makes one at a time in the Rust code, runs
# the test, restores the file. Exit 0 only if every error is caught. tools/check-small-errors.sh Measurement tries only those for that
# test. Takes some minutes; needs a clean src/ and a built bridge (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=quick
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'git checkout -q -- src; SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1' EXIT
missed=0 only=${1:-}
try() { # test, file, text to replace (must occur once), new text
  local test=$1; shift
  [[ -z $only || $only == "$test" ]] || return
  OLD=$2 NEW=$3 uv run python - "$1" <<'PY' || { echo "CANNOT APPLY $1: $2"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1; then echo "NO BUILD $1: $3"; missed=1
  elif result=$(tools/java.sh ${test}Parity 200 2>&1 | tail -1); [[ $result == *"VALUES DIFFER" ]]; then echo "CAUGHT $test, $result | $1: $3"
  else echo "MISSED $test, $result | $1: $3"; missed=1; fi
  git checkout -q -- "$1"
}
m=src/attitude/moving.rs
try Attitude $m "let jerk = Vector3::combine([-3.0 * p.dot(v) / r2," "let jerk = Vector3::combine([-3.0 * (p.dot(v) / r2),"
try Attitude $m "let second = (linear_combination(u, w) + v[0] * v[0]" "let second = (linear_combination(u, w) - v[0] * v[0]"
try Attitude $m "(k..6).fold(0.0, |sum, i| sum + y[i] * v[i]) / (diagonal[k] * v[k])" "(k..6).fold(0.0, |sum, i| sum + y[i] * v[i]) / diagonal[k] / v[k]"
try Attitude $m "from_earth.rate.cross(v)]" "earth.rate.cross(v)]"
try Attitude $m "Vector3::PLUS_K.cross(phasing).normalize()" "Vector3::PLUS_K.cross(phasing.normalize())"
try Attitude $m "p.cross(velocity).scale(1.0 / p.dot(p))" "p.cross(velocity).scale(1.0 / p.norm_sq())"
try Attitude $m "axis.scale(rate / axis.norm())" "axis.normalize().scale(rate)"
try Attitude $m "Self::North => ground(|sp, cp, sl, cl| [-(cl * sp)," "Self::North => ground(|sp, cp, sl, cl| [(cl * sp),"
try Attitude src/lof.rs "Second::vector(v, a, keplerian_jerk(p, v, a))" "Second::vector(v, a, Vector3::ZERO)"
try Attitude src/math/second.rs "dd: (self.dd - 2.0 * d * d) / twice" "dd: self.dd / twice - d * d / v"
try Attitude src/geodetic.rs "[r * cl, r * sl, sp * (n * (g * g))]" "[r * cl, r * sl, sp * (n * g * g)]"
m=src/measurements.rs
try Measurement $m "count > 10 ||" "count > 1 ||"
try Measurement $m "<= 2.0 * ulp(delay)" "<= 1e6 * ulp(delay)"
try Measurement $m "Kind::Range { two_way: false } => one(date.since(satellite.stamp(date.shifted(-signal.first()?))) * C)" "Kind::Range { two_way: false } => one(signal.first()? * C)"
try Measurement $m "let p = ellipsoid.geodetic(origin);" "let p = Geodetic { latitude, longitude, altitude };"
try Measurement $m "(q - p).normalize().dot(w - v)" "(receiver - p).normalize().dot(w - v)"
try Measurement $m "Some([wrap(sight.alpha(), near), sight.delta()])" "Some([wrap(sight.alpha(), 0.0), sight.delta()])"
try Measurement $m "let sight = axes.apply(signal.sight(date.shifted(-signal.first()?))?.normalize());" "let sight = axes.apply(signal.sight(date.shifted(-signal.first()?))?);"
m=src/measurements/partials.rs
try Measurement $m "let q = turned(quaternion(spin.rotation), rate.0, date.shift);" "let q = quaternion(spin.rotation);"
try Measurement $m "let a = r / (-(r * v.norm_sq() / mu) + number(2.0));" "let a = (-(r * v.norm_sq() / mu) + number(2.0)).inverse() * r;"
try Measurement $m "let there = orbit.at(date.later(-signal.from(date.later(-signal.first()?), true)?))?;" "let there = orbit.shifted(-signal.from(date.later(-signal.first()?), true)?)?;"
try Measurement src/measurements.rs "self.position.scale(self.mu / (r * r * r))" "self.position.scale(self.mu / r / r / r)"
try Measurement src/measurements.rs "(tolerance, a) = (mu * 1e-9," "(tolerance, a) = (mu * 1e-6,"
try Measurement $m "a: other + p.scale(-mu / (r2.sqrt() * r2))" "a: other + q.scale(-mu / (r2.sqrt() * r2))"
exit $missed
