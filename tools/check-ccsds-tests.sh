#!/usr/bin/env bash
# Shows that the comparisons of CCSDS messages notice small errors: makes one at a time in the Rust code, runs the test, restores the
# file. Exit 0 only if every error is caught. tools/check-ccsds-tests.sh ACM tries only those for that kind. Takes some minutes; needs a clean src/ and a built bridge (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=quick
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'git checkout -q -- src; SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1' EXIT
missed=0 only=${1:-}
try() { # test, file, text to replace (must occur once), new text
  [[ -z $only || $1 == *" $only"* ]] || return
  OLD=$3 NEW=$4 uv run python - "$2" <<'PY' || { echo "CANNOT APPLY $2: $3"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1; then echo "NO BUILD $2: $4"; missed=1
  elif result=$(tools/java.sh $1 2>&1 | tail -1); [[ $result == *"TESTS FAILED" ]]; then echo "CAUGHT $1, $result | $2: $4"
  else echo "MISSED $1, $result | $2: $4"; missed=1; fi
  git checkout -q -- "$2"
}
c="CcsdsParity 5 0"
try "$c OPM" src/ephemeris/decimal.rs "let up = last > 5 ||" "let up = last > 6 ||"
try "$c OPM" src/ccsds/write.rs "while digits > 3 &&" "while digits > 5 &&"
try "$c OMM" src/ccsds/odm.rs "fast::cbrt(mu / (n * n))" "fast::cbrt(mu / n / n)"
try "$c CDM" src/ccsds/token.rs "read_number(t.content)? * unit.scale" "read_number(t.content)? / (1.0 / unit.scale)"
try "$c TDM" src/ccsds/tdm.rs "read_number(value)? * scale" "read_number(value)? / (1.0 / scale)"
try "$c AEM" src/ccsds/turn.rs "sum.scale(1.0 / (n - 1) as f64)" "sum.scale(1.0 / n as f64)"
try "$c AEM" src/ccsds/aem.rs "read_number(word)? * units[n]" "read_number(word)? / (1.0 / units[n])"
try "CcsdsParity 60 0 APM" src/ccsds/turn.rs "TAU / c[5]" "TAU * (1.0 / c[5])"
try "$c OCM" src/ccsds/ocm.rs "\"UTM\" if column < row => {}" "\"UTM\" if column > row => {}"
try "$c ACM" src/math/rotation.rs "m[0][i] * x[0][j] + m[1][i] * x[1][j] + m[2][i] * x[2][j]" "m[0][i] * x[0][j] + (m[1][i] * x[1][j] + m[2][i] * x[2][j])"
try "$c ACM" src/ccsds/turn.rs "let k = s.divide(norm);" "let k = s * norm.reciprocal() * 1.0000000000000002;"
try "$c ACM" src/ccsds/acm.rs "(true, true) => start >= old" "(true, true) => start <= old"
try "$c NDM" src/ccsds/ndm.rs "ndm.comments.push(normalized(&comment))" "ndm.comments.insert(0, normalized(&comment))"
try "$c OPM" src/ccsds/write.rs "self.number(label, v / scale, &unit)" "self.number(label, v * (1.0 / scale), &unit)"
try "$c ACM" src/units.rs "Fraction(1, 2) => \"**0.5\".into()" "Fraction(1, 2) => \"**.5\".into()"
try "$c AEM" src/ccsds/aem.rs "*v /= unit" "*v *= 1.0 / unit"
try "$c APM" src/ccsds/apm.rs "(\"IXY\", \"I12\")" "(\"IXY\", \"I21\")"
try "$c OCM" src/ccsds/ocm.rs "push_value(&mut out.text, v / u.scale)" "push_value(&mut out.text, v * (1.0 / u.scale))"
try "$c OCM" src/ccsds/write.rs "if second < 10.0" "if second <= 10.0"
try "$c OCM" src/ccsds/ocm.rs "is_none_or(|f| !matches!(f.kind, Orbit | Spacecraft))" "is_some_and(|f| !matches!(f.kind, Orbit | Spacecraft))"
try "$c ACM" src/ccsds/acm.rs "push_value(&mut out.text, v / scale)" "push_value(&mut out.text, v * (1.0 / scale))"
try "$c NDM" src/ccsds/ndm.rs "self.messages.iter().try_for_each(" "self.messages.iter().rev().try_for_each("
exit $missed
