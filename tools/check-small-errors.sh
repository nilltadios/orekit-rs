#!/usr/bin/env bash
# Shows that the comparisons of attitudes with rates, of measurements, of orbit determination, of first orbits, of collisions, of mean elements of two-line elements for states and of files that are written or in ORBEX format notice small errors: makes one at a time in the Rust code, runs
# the test, restores the file. Exit 0 only if every error is caught. tools/check-small-errors.sh Measurement tries only those for that
# test. Takes some minutes; needs a clean src/ and a built bridge (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=quick
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'git checkout -q -- src; SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1' EXIT
missed=0 checked= only=${1:-}
try() { # test, file, text to replace (must occur once), new text
  local test=$1 cases=200; shift
  [[ $test == Estimation ]] && cases=5
  # some errors show only for many measurements, a bias of the second angle alone, or outliers
  [[ $test == Estimation && $3 =~ large|bias|is_outlier ]] && cases=8
  [[ $test == InitialOrbit ]] && cases=3000
  [[ $test == Crd ]] && cases=1000
  [[ $test == EphemerisFile ]] && cases=40
  [[ $test == GnssFiles ]] && cases=20
  [[ $test == Data ]] && cases=300
  [[ $test == Daf ]] && cases=2000
  [[ $test == Units ]] && cases=50000
  [[ $test == TimeFiles ]] && cases=40000
  [[ -z $only || $only == "$test" ]] || return
  # without an error the comparison must pass, or it would seem to catch all of them
  if [[ $checked != *" $test:$cases "* ]]; then
    checked+=" $test:$cases "
    SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1
    result=$(tools/java.sh ${test}Parity $cases 2>&1 | tail -1)
    [[ $result == *IDENTICAL* ]] || { echo "FAILS WITHOUT AN ERROR $test, $result"; missed=1; }
  fi
  OLD=$2 NEW=$3 uv run python - "$1" <<'PY' || { echo "CANNOT APPLY $1: $2"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1; then echo "NO BUILD $1: $3"; missed=1
  elif result=$(tools/java.sh ${test}Parity $cases 2>&1 | tail -1); [[ $result =~ (DIFFER|FAILED)$ ]]; then echo "CAUGHT $test, $result | $1: $3"
  else echo "MISSED $test, $result | $1: $3"; missed=1; fi
  git checkout -q -- "$1"
}
m=src/attitude/moving.rs
try Attitude $m "let jerk = Vector3::combine([-3.0 * p.dot(v) / r2," "let jerk = Vector3::combine([-3.0 * (p.dot(v) / r2),"
try Attitude $m "let second = (linear_combination(u, w) + v[0] * v[0]" "let second = (linear_combination(u, w) - v[0] * v[0]"
try Estimation src/math/matrix.rs "let factor = 1.0 / (diagonal[k] * v[k]);" "let factor = 1.0 / diagonal[k] / v[k];"
try Attitude $m "from_earth.rate.cross(v)]" "earth.rate.cross(v)]"
try Attitude $m "Vector3::PLUS_K.cross(phasing).normalize()" "Vector3::PLUS_K.cross(phasing.normalize())"
try Attitude $m "p.cross(velocity).scale(1.0 / p.dot(p))" "p.cross(velocity).scale(1.0 / p.norm_sq())"
try Attitude $m "axis.scale(rate / axis.norm())" "axis.normalize().scale(rate)"
try Attitude $m "Self::North => ground(|sp, cp, sl, cl| [-(cl * sp)," "Self::North => ground(|sp, cp, sl, cl| [(cl * sp),"
try Attitude src/lof.rs "Second::vector(v, a, keplerian_jerk(p, v, a))" "Second::vector(v, a, Vector3::ZERO)"
try Attitude src/math/second.rs "dd: (self.dd - 2.0 * d * d) / twice" "dd: self.dd / twice - d * d / v"
m=src/measurements.rs
try Measurement src/geodetic.rs "(altitude + n * (g * g))" "(altitude + n * g * g)"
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
try Measurement $m "let there = orbit.at(date.later(-signal.from(emission, true)?))?;" "let there = orbit.shifted(-signal.from(emission, true)?)?;"
try Measurement src/measurements.rs "self.position.scale(self.mu / (r * r * r))" "self.position.scale(self.mu / r / r / r)"
try Measurement src/measurements.rs "(tolerance, a) = (mu * 1e-9," "(tolerance, a) = (mu * 1e-6,"
try Measurement $m "a: other + p.scale(-mu / (r2.sqrt() * r2))" "a: other + q.scale(-mu / (r2.sqrt() * r2))"
m=src/estimation/batch.rs
try Estimation $m "<= limits.threshold" "<= 1e4 * limits.threshold"
try Estimation $m "map(|(p, u)| rounded(*p, u))" "map(|(p, _)| *p)"
try Estimation $m "o.date.since(date.shifted(estimate.dt))" "o.date.since(date)"
try Estimation $m "let large = columns[0].len() * columns.len() > 4096;" "let large = false;"
try Estimation $m "distance(first) <= distance(last)" "distance(first) >= distance(last)"
try Estimation $m "next.sort_by_key(|n| n.0);" ""
m=src/estimation.rs
try Estimation $m "let speed = mu * position / (v.norm() * p.norm_sq());" "let speed = mu * position / v.norm() / p.norm_sq();"
try Estimation $m "(column[r] + self.dt * rate[r])" "column[r]"
try Estimation $m "o.bias[..o.quantity.width()].iter().flatten().nth(j) == Some(&(k - coefficients))" "o.bias[j] == Some(k - coefficients)"
try Estimation $m "const COEFFICIENT: f64 = 0.125;" "const COEFFICIENT: f64 = 0.1;"
m=src/estimation/filter.rs
try Estimation $m "*x = *x * b.scale / a.scale;" "*x *= b.scale / a.scale;"
try Estimation $m "(o.value[j] - predicted[j]) / o.sigma[j]" "(o.value[j] - predicted[j]) * (1.0 / o.sigma[j])"
try Estimation $m "&rest, dot_by_four)" "&rest, dot)"
try Estimation $m "model.steps(&self.state)" "model.steps(&[7e6, 0.0, 0.0, 0.0, 7e3, 0.0, 0.0])"
try Estimation src/propagation/ode.rs "1.0 - twice, theta * (2.0" "1.0 - theta, theta * (2.0"
try Estimation $m "let left_out = o.is_outlier(&predicted, self.count + 1, None)" "let left_out = o.is_outlier(&predicted, self.count, None)"
try Estimation src/estimation/unscented.rs "o.is_outlier(&last, self.count + 1, None)" "o.is_outlier(&predicted, self.count + 1, None)"
try Estimation src/estimation/unscented.rs "(1.0 - alpha * alpha + beta)" "1.0 - alpha * alpha + beta"
try Estimation src/estimation/unscented.rs "s / l[j][j]" "s * (1.0 / l[j][j])"
try Estimation src/estimation/unscented.rs "for point in &mut *others { point[i] -= *x; }" ""
try Estimation src/estimation/unscented.rs "model.steps(&state)" "model.steps(&self.state)"
try Estimation src/estimation/smoother.rs "if let (true, Some(b)) = (left_out, &mut before) { b.point.clone_from(&self.point); }" ""
try Estimation src/estimation/smoother.rs "(true, Some(b))" "(false, Some(b))"
try Estimation src/estimation/filter.rs "if left_out { dot } else { dot_by_four }" "dot_by_four"
try Estimation src/estimation/unscented.rs "            state[6] = mass;" ""
try Estimation src/estimation.rs "const THRUST: f64 = 0.03125;" "const THRUST: f64 = 0.03;"
try Estimation src/propagation/maneuvers.rs "nominal: thrust, ..self }" "nominal: thrust, flow: self.flow * thrust / self.nominal, ..self }"
m=src/measurements/correction.rs
try Estimation $m "if two_way { 2.0 }" "if two_way { 1.0 }"
try Estimation $m "const LATER: f64 = 10.0;" "const LATER: f64 = 9.0;"
try Estimation $m "let orbit = Orbit::of(&satellite.after(dt)?);" "let orbit = Orbit::of(satellite);"
try Estimation $m "*second += refraction.at(*second)" "*second -= refraction.at(*second)"
m=src/troposphere/delays.rs
try Estimation $m "(pow(x, 5.225 - 1.0) * x)" "(pow(x, 5.225) * x)"
try Estimation $m "((sine + number(0.01)) * a / number(b)).inverse()" "((sine + number(0.02)) * a / number(b)).inverse()"
try Estimation $m "(number(a2) / (sine + number(a3)) + sine)" "(number(a2) / (sine + number(a2)) + sine)"
try Estimation src/estimation.rs "e[j] * self.sigma[j]" "e[j]"
m=src/math/levenberg_marquardt.rs
try Estimation $m "const FIRST_STEP: f64 = 100.0;" "const FIRST_STEP: f64 = 10.0;"
try Estimation $m "0.1 * radius || low == 0.0" "0.05 * radius || low == 0.0"
try Estimation $m "if !accepted { current.columns = next.columns; }" ""
try Estimation $m "work[pj] *= scale[pj] / length;" "work[pj] /= length;"
m=src/estimation/initial.rs
try InitialOrbit $m "let b = d.cross(r2);" "let b = r2.cross(d).scale(-1.0000000000000002);"
try InitialOrbit $m "mu / 12.0 / (n * n * n)" "mu / (12.0 * n * n * n)"
try InitialOrbit $m "- 4.0 * d1 * d1 / d_sq - r * r" "- 4.0 * d1 * d1 / d_sq - position.norm_sq()"
try InitialOrbit $m "[o1, o3, o3])?" "[o1, self.observers[1], o3])?"
try InitialOrbit $m "a.swap(max, col);" "let _ = &mut a;"
try InitialOrbit $m "miss.abs() > 1e-14" "miss.abs() > 1e-13"
try InitialOrbit $m "sights[1].cross(c).cross(sights[1]).normalize();" "sights[1].cross(c).cross(sights[1]);"
try InitialOrbit $m "Self::CommonPerpendicular, Self::Near" "Self::Near, Self::CommonPerpendicular"
m=src/math/polynomial.rs
try InitialOrbit $m "if c.abs() < d.abs() {" "if true {"
try InitialOrbit $m "let square = g * g;" "let square = Complex { re: g.re * g.re - g.im * g.im, im: 2.0 * g.re * g.im };"
m=src/collision.rs
try Collision $m "sx / sy * sx / sy" "sx * sx / (sy * sy)"
try Collision $m "0.015 * step - r" "0.015 * (step - r)"
try Collision $m "stage >= 4" "stage >= 3"
try Collision $m "(b * b).sqrt() }, d);" "(b * b).sqrt() }, d * (1.0 + f64::EPSILON));"
try Collision $m "atan(r - sign * (1.0 + pow(r, 2.0)).sqrt())" "atan(r - sign * (1.0 + r * r).sqrt() * (1.0 + f64::EPSILON))"
try Collision $m "Representation::Inertial(_) => *second.covariance," "Representation::Inertial(Variables::Cartesian) => *second.covariance,"
try Collision $m "mean + ((upper - mean)" "mean - ((upper - mean)"
m=src/math/special.rs
try Collision $m "if x >= 1.5 {" "if x >= 1.4 {"
try Collision $m "<= EPSILON ||" "<= 1e-14 ||"
m=src/dsst/zonal.rs
try MeanElements $m "const TOLERANCE: f64 = 1e-4;" "const TOLERANCE: f64 = 1e-3;"
try MeanElements $m "c2 * g * (n + 1) as f64" "c2 * g * ((n + 1) as f64 * (1.0 + f64::EPSILON))"
try MeanElements $m "-c1 / 2.0]);
        }
        if j + 2" "c1 / 2.0]);
        }
        if j + 2"
m=src/dsst/tesseral.rs
try MeanElements $m "e if e <= 0.02 => 4" "e if e <= 0.02 => 5"
try MeanElements $m "12.min(field.degree as i32 + 4)" "13.min(field.degree as i32 + 4)"
try MeanElements $m "4.min(degree - 2)" "4.min(degree - 1)"
try MeanElements $m "f64::max(10.0, 864000.0 / period)" "f64::max(11.0, 864000.0 / period)"
try MeanElements $m "let parity = if s < 0 && s % 2 != 0" "let parity = if s % 2 != 0"
m=src/dsst/third_body.rs
try MeanElements $m "1e-1 } else { 1.9e-6 }" "1e-1 } else { 1.9e-5 }"
try MeanElements $m "f64::max(0.0025, 0.5 * x.e)" "f64::max(0.0025, x.e)"
try MeanElements $m "cos[3] -= (c0 + c2)" "cos[3] -= (c0 - c2)"
try MeanElements $m "x.e * by_b + if x.e" "x.e * own + if x.e"
m=src/dsst/surface.rs
try MeanElements $m "self.rule.unwrap_or(RULES[RULES.len() - 1])" "RULES[RULES.len() - 1]"
try MeanElements $m "u2 += u[j + l] * rho(l)" "v2 += u[j + l] * rho(l)"
m=src/dsst/osculating.rs
try MeanElements $m "sum[i] += c[i] * cos;
                            sum[i] += s[i] * sin;" "sum[i] += c[i] * cos + s[i] * sin;"
try MeanElements $m "kind: Anomaly::True });" "kind: Anomaly::Eccentric });"
m=src/dsst/surface.rs
try MeanElements $m "{ 6.0e-10 }" "{ 6.0e-12 }"
try MeanElements $m "- lost[j];" ";"
try MeanElements $m ".abs() >= 1.0e-6" ".abs() >= 1.0e-3"
m=src/dsst/hansen.rs
try MeanElements $m "const SLICE: i32 = 10;" "const SLICE: i32 = 11;"
m=src/dsst/coefficients.rs
try MeanElements $m "&list(&[&[0.0, -d], &[-d]])" "&list(&[&[0.0, -d], &[d]])"
try MeanElements src/math/polynomial.rs "slope * x + value" "linear_combination([slope, value], [x, 1.0])"
try MeanElements src/dsst.rs "atan((x.q * x.q + x.p * x.p).sqrt())" "atan((x.q * x.q + x.p * x.p).sqrt() * (1.0 + f64::EPSILON))"
m=src/tle/generation.rs
try Tle $m "tolerance: 1.0e-10" "tolerance: 1.0e-9"
try Tle $m "-w.y / (1.0 + w.z)" "-w.y * (1.0 / (1.0 + w.z))"
try Tle $m "Anomaly::True).ok_or" "Anomaly::Mean).ok_or"
try Tle $m "size < 1.0e-9 { -9 }" "size < 1.0e-6 { -6 }"
try Tle $m "(normalize_angle(anomaly, PI) + epoch" "(anomaly + epoch"
m=src/crd.rs
try Crd $m "Value::Whole((f.whole(i)? == 1) as i32)" "Value::Whole(f.whole(i)?)"
try Crd $m "date.since(pass.session.start?) < -36000.0" "date.since(pass.session.start?) < 0.0"
try Crd $m "known(f.number(7)? * PICO, -PICO)" "f.number(7)? * PICO"
try Crd $m "f.number(2)? * 1.0e-3, temperature" "f.number(2)? / 1000.0, temperature"
try Crd $m "partition_point(|w| w.date <= date)" "partition_point(|w| w.date < date)"
try Crd $m "if x == -unit { f64::NAN }" "if x == -1.0 { f64::NAN }"
try Crd $m "pass.ranges.last()?.date" "pass.ranges.first()?.date"
try Crd $m ".replace(\" -na\", \" NaN\")" ""
try Crd $m "x * before + y * after" "x + (y - x) * after"
m=src/crd/write.rs
try Crd $m "t.second.attos >= 500_000_000_000_000_000" "t.second.attos >= 0"
try Crd $m "&[(3, 1.0e9), (2, 1.0), (1, 1.0), (1, 1.0e-3)" "&[(3, 1.0e9), (2, 1.0), (1, 1.0), (2, 1.0e-3)"
try Crd $m "0 => line.replace(',', \".\")" "0 => line"
try Crd $m "rounded_up(60, places as u32)" "rounded_up(61, places as u32)"
m=src/sp3/write.rs
try Sp3 $m "fast::log(accuracy / unit) / fast::log(base)" "(accuracy / unit).log2() / base.log2()"
try Sp3 $m "(date).abs() <= 0.001 * self.interval" "(date).abs() <= 0.0"
try Sp3 $m "if after >= 1.0e6 { (before, after) = (before + 1.0, 0.0); }" ""
try Sp3 $m "(x.abs() - before) * 1.0e6" "x.abs() * 1.0e6 - before * 1.0e6"
try Sp3 $m "flag(4, 'M')" "flag(1, 'M')"
m=src/ephemeris/cpf.rs
try EphemerisFile $m ".rounded_up(60, 6)" ""
try EphemerisFile $m "if h.version != 1" "if h.version == 1"
m=src/ephemeris/iirv.rs
try EphemerisFile $m "if *x > 0 { ' ' }" "if *x >= 0 { ' ' }"
try EphemerisFile $m "if x >= 0.0 || n == 0 { \" \" }" "if x >= 0.0 { \" \" }"
try EphemerisFile $m "if v.day_of_year < last { year += 1; }" ""
try EphemerisFile $m "whole(after)? as f64 / 10_i64.pow(places as u32) as f64" "whole(after)? as f64 * 0.1_f64.powi(places as i32)"
m=src/orbex.rs
try Orbex $m "Rotation { q0: -q.q0, ..q }" "Rotation { q1: -q.q1, q2: -q.q2, q3: -q.q3, ..q }"
try Orbex $m "i == 5 && matches!(c, b'-' | b'.')" "i == 5"
try Orbex $m "values[i] * u)" "values[i] / (1.0 / u))"
try Orbex $m "t.get(..length)?" "t.get(..26)?"
try Orbex $m ".all(|(c, flag)| c == b' ' || c == flag)" ".all(|(c, _)| c != b'-')"
m=src/frames/eop_files.rs
try EopFiles $m "ARC_SECOND * (1.0 / JULIAN_DAY), ARC_SECOND * (1.0 / JULIAN_DAY), MILLI" "ARC_SECOND / JULIAN_DAY, ARC_SECOND / JULIAN_DAY, MILLI"
try EopFiles $m "self.from[k] >= other.from[k]" "self.from[k] <= other.from[k]"
try EopFiles $m "ut1_utc: MILLI * v[2]" "ut1_utc: v[2] / 1000.0"
try EopFiles $m "if !rapid || place.is_nan()" "if rapid || place.is_nan()"
try EopFiles $m "(entry.dx, entry.dy, entry.dd_psi, entry.dd_epsilon) = (0.0, 0.0, 0.0, 0.0);" ""
m=src/propagation/icgem/formats.rs
try GravityFile $m "d * (1.0 / JULIAN_YEAR)" "d / JULIAN_YEAR"
try GravityFile $m "hour: 12, minute: 0" "hour: 0, minute: 0"
try GravityFile $m "*place != [0.0; 2]" "true"
try GravityFile $m "before.len() < 2 &&" ""
m=src/units.rs
try Units $m "Fraction(1, 2) => t.scale.sqrt()" "Fraction(1, 2) => fast::pow(t.scale, 0.5)"
try Units $m "scale: 1.0 / t.scale" "scale: t.scale"
try Units $m "3 => fast::cbrt(s)" "3 => fast::pow(s, 1.0 / 3.0)"
try Units $m "factor: from.scale / to.scale" "factor: from.scale * (1.0 / to.scale)"
try Units $m "'\\u{a0}' | " ""
m=src/time/leaps.rs
try TimeFiles $m "unwrap_or(start.year)" "or(from_year)?"
try TimeFiles $m "take_while(|j| **j <= first)" "take_while(|j| **j < first)"
try TimeFiles $m "(b.1 - a.1).abs() > 0.5" "(b.1 - a.1) > 0.5"
try TimeFiles $m "julian?.ceil()" "julian?.floor()"
m=src/time/codes.rs
try TimeFiles $m "b as i64 * n / d" "b as i64 * (n / d)"
try TimeFiles $m "(time.seconds / 60).min(1439)" "(time.seconds / 60)"
try TimeFiles $m "last.j2000_day() + number(&time[2..4])" "last.j2000_day() + 1 + number(&time[2..4])"
m=src/compress.rs
try TimeFiles $m "FIRST + table.entries.len() >= 1 << codes.width" "FIRST + table.entries.len() > 1 << codes.width"
try TimeFiles $m ".div_ceil(group) * group" ".div_ceil(8) * 8"
try TimeFiles $m "table.entries.len() < table.room" "table.entries.len() + 1 < table.room"
m=src/daf.rs
try Daf $m "128.. => char::from_u32(0xFF00 | b as u32).unwrap()," ""
try Daf $m "if part.len() < COMMENT { out.push(END_OF_COMMENT); }" "if part.len() < COMMENT && i + 1 == records { out.push(END_OF_COMMENT); }"
try Daf $m "(start / RECORD + 2) * NUMBERS + 1" "(start / RECORD + 2) * NUMBERS"
try Daf $m "COMMENT.max(arrays.len() * size)" "arrays.len() * size"
try Daf $m "sum::<usize>().div_ceil(NUMBERS))" "sum::<usize>() / NUMBERS + 1)"
m=src/gnss/sinex.rs
try GnssFiles $m "self.start.is_none() || from < self.start" "true"
try GnssFiles $m "until.ok_or(SAME)? > self.end.ok_or(SAME)?" "until.ok_or(SAME)? >= self.start.ok_or(SAME)?"
try GnssFiles $m "if used { *old = new.into(); }" "*old = new.into();"
m=src/frames/eop_files.rs
try GnssFiles $m "found.iter().map(|o| (o.date, o.values)).chain(ends)" "ends.chain(found.iter().map(|o| (o.date, o.values)))"
try GnssFiles $m "TimeOffset::new(0, -1)" "TimeOffset::new(0, 0)"
try GnssFiles $m "if psi != 0.0 && epsilon != 0.0" "if psi != 0.0"
m=src/gnss/clock.rs
try GnssFiles $m "step <= SAME_DATE" "step < 0.0"
try GnssFiles $m "step > max_gap" "step >= max_gap"
try GnssFiles $m "header.satellites.retain(|s| everywhere(&s.to_string()));" ""
try GnssFiles $m "filter(|s| !s.1.1.is_empty())" "filter(|_| true)"
m=src/data.rs
try Data $m "a.0.encode_utf16().cmp(b.0.encode_utf16())" "a.0.cmp(&b.0)"
try Data $m "if search.found { break; }" ""
try Data $m "[EopFormat::Finals, EopFormat::Xml, EopFormat::C04, EopFormat::BulletinB, EopFormat::BulletinA, EopFormat::Csv]" "[EopFormat::Finals, EopFormat::Xml, EopFormat::C04, EopFormat::BulletinB, EopFormat::BulletinA]"
try Data $m "> 5.0 * JULIAN_DAY" "> 6.0 * JULIAN_DAY"
try Data $m "(finals2000A)" "(finals)"
m=src/inflate.rs
try Data $m "(258, 0)]" "(257, 0)]"
try Data $m "bits.held >>= bits.count % 8;" ""
try Data $m "|| packed == u32::MAX)" ")"
try Data $m "let n = if fits(4) { 4 } else { 8 };" "let n = 4;"
m=src/frames/eop_files.rs
try Data $m "Date { month: 12, day: 31, ..Date::from_mjd(mjd) }.mjd()" "mjd"
exit $missed
