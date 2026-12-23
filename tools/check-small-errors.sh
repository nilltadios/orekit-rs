#!/usr/bin/env bash
# Shows that the comparisons of attitudes with rates, of measurements, of orbit determination, of first orbits, of less common forces, of collisions, of mean elements, of two-line elements for states, of what is made of GNSS observations, of how navigation satellites turn, and of messages notice small errors: makes one at a time in the Rust code, runs
# the test, restores the file. Exit 0 only if every error is caught. tools/check-small-errors.sh Measurement tries only those for that
# test, and with a second argument only those with that in the replaced text. Takes some minutes; needs a clean src/ and a built bridge (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=quick
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'git checkout -q -- src; SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1' EXIT
missed=0 only=${1:-} part=${2:-}
try() { # test, file, text to replace (must occur once), new text
  local test=$1 cases=200; shift
  [[ $test == Estimation ]] && cases=5
  # some errors show only for many measurements, a bias of the second angle alone, or outliers
  [[ $test == Estimation && $3 =~ large|bias|is_outlier ]] && cases=8
  [[ $test == InitialOrbit ]] && cases=3000
  [[ $test == Crd ]] && cases=1000
  [[ $test == Partials ]] && cases="epoch 12"
  [[ $test == ForcePartials ]] && cases=100
  [[ $test == Event ]] && cases="200 drivers,magnetic,adjustable"
  [[ -z $only || $only == "$test" ]] && [[ $2 == *"$part"* ]] || return
  OLD=$2 NEW=$3 uv run python - "$1" <<'PY' || { echo "CANNOT APPLY $1: $2"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1; then echo "NO BUILD $1: $3"; missed=1
  elif result=$(tools/java.sh ${test}Parity $cases 2>&1 | tail -1); [[ $result == *"DIFFER" ]]; then echo "CAUGHT $test, $result | $1: $3"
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
f=src/attitude/free.rs
try Attitude $f "let n3 = if a1.cross(a2).dot(a3) > 0.0 { n3 } else { -n3 };" "let n3 = if a1.cross(a2).dot(a3) > 0.0 { -n3 } else { n3 };"
try Attitude $f "absolute: [slope * period * 1.0e-13]" "absolute: [(slope * period * 1.0e-13).abs()]"
try Attitude $f "s1 * t * v.cn * v.dn" "s1 * t * -v.sn * v.dn"
try Attitude $f "let k = self.steps.partition_point(after)" "let k = (self.steps.partition_point(after) + 1)"
try Attitude $f "else { t / time_scale - 0.5 * period }" "else { t / time_scale + 0.5 * period }"
try Attitude src/math/elliptic.rs "if inner < 1.0e-9 { Method::NearZero }" "if inner < 1.0e-8 { Method::NearZero }"
try Attitude src/math/elliptic.rs "turned = add(turned);
        t1 +=" "t1 +="
try Attitude src/math/elliptic.rs "2.0 * complete(self.m) - u" "complete(self.m) - u"
try Attitude src/attitude/table.rs "t.0 <= date" "t.0 < date"
try Attitude src/attitude/table.rs "Sample { dt: epoch.since(date), gap, motion }" "Sample { dt: -date.since(epoch) * (1.0 + 1e-15), gap, motion }"
try Attitude src/ccsds/turn.rs "0.5 * linear_combination([inv, -2.0 * inv * d[0]," "0.5 * linear_combination([inv, -inv * d[0],"
try Attitude $m "if (p - from).dot(sight) < 0.0 { return None; }" ""
try Attitude src/ellipsoid.rs "if (near - start).abs() < (far - start).abs() { near } else { far }" "far"
try Attitude src/ellipsoid.rs "let near = if b < 0.0 { (b - s) / a } else { c / (b + s) };" "let near = (b - s) / a;"
q=src/attitude/sequence.rs
try Attitude $q "let wanted = if event.increasing" "let wanted = if !event.increasing"
try Attitude $q "if !forward && s.past != s.future { d.measure" "if false { d.measure"
try Attitude $q "line.phase(date) != Phase::Law(if forward { s.past } else { s.future })" "line.phase(date) == Phase::Law(if forward { s.future } else { s.past })"
try Attitude $q "line.first = Phase::Law(s.past);" "line.first = Phase::Law(self.first);"
try Attitude $q "find(|p| p.0 <= date)" "find(|p| p.0 < date)"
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
m=src/gnss/ambiguity.rs
try GnssProcessing $m "diagonal[i] -= l * l * inverse;" "diagonal[i] -= l * (l * inverse);"
try GnssProcessing $m "diagonal[i] -= l * l * d;" "diagonal[i] -= l * l * d * (1.0 + f64::EPSILON);"
try GnssProcessing $m "if times > 0.0 {" "if times != 0.0 {"
try GnssProcessing $m "distances[count - 1] * 1.1" "distances[count - 1] * 1.2"
try GnssProcessing $m "radius = distance;" "radius = found[found.len().min(count) - 1].distance;"
try GnssProcessing $m "if seen >= count { found.pop(); }" "if seen > count { found.pop(); }"
try GnssProcessing $m "1.0 / (2.0 * d[0]) - 1.0)" "1.0 / (2.0 * d[0])) - 1.0"
try GnssProcessing $m ".distance <= ratio)" ".distance < ratio)"
m=src/gnss/slips.rs
try GnssProcessing $m "track.last = (track.last + 1) % self.count;" "track.last = track.last % self.count;"
try GnssProcessing $m ".abs() > self.gap" ".abs() >= self.gap"
try GnssProcessing $m "a.wavelength() * phase - range" "phase - range"
m=src/gnss/smoothing.rs
try GnssProcessing $m "broken: true" "broken: false"
try GnssProcessing $m "{ -metres } else" "{ metres } else"
try GnssProcessing $m "if self.weight > window" "if self.weight >= window"
try GnssProcessing $m "0 | 4.." "0 | 5.."
try GnssProcessing src/gnss/dop.rs "(x + y + z + t).sqrt()" "(x + y + (z + t)).sqrt()"
try GnssProcessing src/gnss/header.rs "7D:B2B" "7D:B02"
m=src/gnss/attitude.rs
try GnssAttitude $m "if distance <= self.trust[0]" "if distance <= 2.0 * self.trust[0]"
try GnssAttitude $m "end.shifted(margin).since(self.date).abs()]" "end.since(self.date).abs()]"
try GnssAttitude $m "self.nodes[middle].red = false;" "self.nodes[parent].red = false;"
try GnssAttitude $m "to_radians(0.07)" "to_radians(0.06)"
try GnssAttitude $m "beta > 0.0 && beta < bias" "beta < bias"
try GnssAttitude $m "last / angle < 0.0 || last / angle > 1.0" "last / angle > 1.0"
try GnssAttitude $m "a, b, 1.0e-8, 50" "a, b, 1.0e-6, 50"
try GnssAttitude $m "acceleration: across(s.dd, c.dd)" "acceleration: Vector3::ZERO"
try GnssAttitude $m "-3.0 * p.dot(v) / r2" "-3.0 * (p.dot(v) / r2)"
try GnssAttitude $m "if approach(found[0]) <= 0.0" "if approach(found[1]) <= 0.0"
try GnssAttitude $m "let closing = beta * change <= 0.0;" "let closing = beta * change >= 0.0;"
try GnssAttitude $m "0.1990, 0.2000, 0.0815" "0.1990, 0.2000, 0.0816"
try GnssAttitude src/bodies.rs "+ (2 * k) as f64 * old[k - 1]" "+ 2.0 * old[k - 1]"
m=src/gnss/rtcm.rs
try GnssMessage $m "if x == top { NAN } else" "if false { NAN } else"
try GnssMessage $m "if x >= top { top - x } else" "if x > top { top - x } else"
try GnssMessage $m "scalb(b.unsigned(10)?, -10) * 1.0e-3" "scalb(b.unsigned(10)?, -10) / 1000.0"
try GnssMessage $m "self.signed(n)? * step * 1.0e-3" "self.signed(n)? * (step * 1.0e-3)"
try GnssMessage $m "BEIDOU: Packing = [(18, -6), (18, -31)" "BEIDOU: Packing = [(18, -6), (18, -30)"
try GnssMessage $m "3 => 5.7" "3 => 5.6"
try GnssMessage $m "100..126 => 2.0" "100..127 => 2.0"
try GnssMessage $m "ids.iter().rposition(" "ids.iter().position("
try GnssMessage $m "1117 => (b'J', 192, 10)" "1117 => (b'J', 192, 11)"
try GnssMessage $m "e5b_data << 6" "e5b_data << 5"
try GnssMessage $m "1461 * (n4 - 1) + nt - 1" "1461 * (n4 - 1) + nt"
try GnssMessage $m "if minutes <= 1440" "if minutes < 1440"
try GnssMessage $m "date(date(week, time)?.week as i32," "date(week,"
try GnssMessage $m "t.iter_mut().skip(m)" "t.iter_mut().skip(first)"
try GnssMessage src/gnss/date.rs "Self::Galileo => 4096" "Self::Galileo => 1024"
m=src/gnss/subframe.rs
try GpsSubFrame $m "(1, 0x2BB1F340)" "(2, 0x2BB1F340)"
try GpsSubFrame $m "0x0B7A89C0" "0x0B7A88C0"
try GpsSubFrame $m "root: w.long(8, -19)" "root: w.long(8, -19).abs()"
try GpsSubFrame $m "cuc: w.scaled(6, 14, 16, -29) * PI" "cuc: w.scaled(6, 14, 16, -29)"
try GpsSubFrame $m "[-30, -27, -24, -24]" "[-30, -27, -24, -23]"
try GpsSubFrame $m "(word + 1, shift + 24)" "(word + 1, shift + 18)"
try GpsSubFrame $m "if shift >= 12" "if shift >= 8"
try GpsSubFrame $m "health(i + 1))" "health(i))"
try GpsSubFrame $m "w.int(10, 22, 8) << 3" "w.int(10, 22, 8) << 2"
try GpsSubFrame $m "(4, 53..=55)" "(4, 53..=54)"
try GpsSubFrame $m "24 - 6 * (i as u32 % 4 + 1)" "18 - 6 * ((i as u32 + 1) % 4)"
try GpsSubFrame $m "Err(Failure::Invalid(page))" "Err(Failure::Invalid(number))"
m=src/forces/gravity.rs
try Force $m "let r = s.p.norm();
    let r2 = r * r;" "let r2 = s.p.norm_sq();
    let r = r2.sqrt();"
try Force $m "to_radians(63.87)" "to_radians(63.870000001)"
try Force $m "let five = 5.0 * (p.z * p.z) / r2;" "let five = 5.0 * (p.z * p.z / r2);"
try Force src/bodies.rs "2.0 * t * old[k] + (2 * k) as f64 * old[k - 1] - older[k]" "2.0 * (t * old[k] + k as f64 * old[k - 1]) - older[k] * (1.0 + f64::EPSILON)"
try Force src/bodies.rs "-moon.0.scale(k) + (barycenter.0 - sun.0)" "(barycenter.0 - moon.0.scale(k)) - sun.0"
m=src/forces/light.rs
try Force $m "translation: origin + frame.translation, ..frame }.position(sun)" "..frame }.position(origin + sun)"
try Force $m "(T::ONE - lit_fraction(&both)) * (both.sun * both.sun) / sun;" "(T::ONE - lit_fraction(&both)) * ((both.sun * both.sun) / sun);"
try Force $m "Place::Earth => Spin { rotation: earth, rate" "Place::Earth => Spin { rotation: Rotation::IDENTITY, rate"
try Force $m "Sunlight::switch(k % 2," "Sunlight::switch(0,"
try Force $m "let behind = -along;" "let behind = -along * (1.0 + 1e-9);"
try Force $m ".norm() / radius.abs() - 1.0 }" ".norm() / radius.abs() - 0.9999 }"
try Force $m "if av >= bv && cv + bv <= av { return T::ONE - b2 / a2; }" ""
try Force $m "inner + 1.5 * self.resolution < horizon" "inner + self.resolution < horizon"
try Force $m "if day > 0.0 {" "if day > -0.01 {"
try Force $m "sum + (c * cosine + s * sine)" "sum + c * cosine + s * sine"
try Force $m "(2 * i + first) as f64 * u" "(2 * i + 1) as f64 * u"
try Force $m "if lit.is_nan() { return" "if false { return"
m=src/forces/craft.rs
try Force $m "let v2 = wind.norm_sq();
        let v = v2.sqrt();" "let v = wind.norm();
        let v2 = v * v;"
try Force $m "(panel.area * along / pressure) * (panel.reflection - 1.0)" "panel.area * along * (panel.reflection - 1.0) / pressure"
try Force $m "PI * i as f64 * golden" "PI * golden * i as f64"
try Force $m "(1.0 - panel.lift) * f.abs()" "f.abs() - panel.lift * f.abs()"
try Force $m "x: y.cross(axis).normalize()" "x: normal.normalize()"
try Force $m "if panel.two_sided && along > 0.0" "if along > 0.0"
try Force src/atmosphere/mod.rs "Known::Table(t) => t.at(date)" "Known::Table(t) => t.at(date.shifted(1e-3))"
try Force src/propagation/mod.rs "chain(light).chain(more)" "chain(more).chain(light)"
try Force src/forces/spans.rs "self.later.iter().map(|s| s.0).collect()" "self.later.iter().map(|s| s.0.shifted(1e-6)).collect()"
try Force src/forces/spans.rs ".rev().find(|s| s.0 <= date)" ".find(|s| s.0 <= date)"
m=src/forces/empirical.rs
try Force $m "sum + (sum * dt + c)" "sum * dt + c"
try Force $m "multiple as f64 * std::f64::consts::TAU / period" "multiple as f64 * (std::f64::consts::TAU / period)"
m=src/forces/engine.rs
try Force $m "flow: -cost.of(unit.scale(thrust)) / (G0 * isp)" "flow: cost.of(unit.scale(thrust)) * (-1.0 / (G0 * isp))"
try Force $m "q.apply_inverse(vector.normalize()).scale(size / mass)" "q.apply_inverse(vector).scale(1.0 / mass)"
try Force $m "Some(increasing == forward)" "Some(increasing)"
try Force $m "(true, 1) => Some(!forward)" "(true, 1) => Some(false)"
try Force $m "!(stop > 0.0)" "true"
try Force $m "return if now == 0.0 {" "return if false {"
try Force $m "if now == 0.0 { return g(0, later(0)) > 0.0 && forward; }" ""
m=src/forces/small.rs
try Force $m "-1.5 * (mu / a).sqrt() / (a * a)" "-1.5 * mean_motion(a, mu) / a"
try Force $m "let dt = 1.0e-5 /" "let dt = 1.0e-4 /"
try Force $m "self.drift * (by[0][3] * dt - self.along(&first))" "self.drift * by[0][3] * dt - self.drift * self.along(&first)"
m=src/propagation/partials/mod.rs
try Partials $m "(0..6).fold(extra[i], |sum, k| sum + factor[i][k] * c[k])" "extra[i] + (0..6).fold(0.0, |sum, k| sum + factor[i][k] * c[k])"
try Partials $m "if self.epoch { None } else {" "if false { None } else {"
try Partials $m "if epoch || variables ==" "if variables =="
try ForcePartials $m "((edge.v - g).abs() < 1.0e-11).then_some" "true.then_some"
m=src/propagation/partials/forces.rs
try Partials $m "d[0] * v.x + d[1] * v.y + d[2] * v.z" "d[2] * v.z + d[1] * v.y + d[0] * v.x"
try Partials $m "linear_combination([gm, -gm], [sat.0[i].d[k], earth.0[i].d[k]])" "gm * (sat.0[i].d[k] - earth.0[i].d[k])"
m=src/propagation/partials/forces.rs
try ForcePartials $m "let whole = self.parameters.contains(&Parameter::Epoch);" "let whole = true;"
try ForcePartials $m "(Gradient::constant(f.v) * factor).d[0]" "f.v * light.area * light.reflection / mass"
m=src/propagation/partials/pointing.rs
try ForcePartials $m "if moving { a * b.inverse() } else { a / b }" "a / b"
try ForcePartials $m "Attitude::Fixed(q) => [q.q0," "Attitude::Fixed(q) => [-q.q0,"
m=src/forces/partials/craft.rs
try ForcePartials $m "let k = f.sqrt().inverse();" "let k = Gradient::ONE / f.sqrt();"
try ForcePartials $m "if f.v < f64::EPSILON / 2.0 { return axis.orthogonal().into(); }" ""
try ForcePartials $m "plus(dot * panel.reflection / pressure, -(diffuse / 3.0))" "(dot * panel.reflection / pressure - Gradient::constant(diffuse) * (1.0 / 3.0))"
try ForcePartials $m "k: 2 * span + i" "k: 2 * span + 1 - i"
try ForcePartials $m "if span == 0 { [DragFactor, DragCoefficient] } else" "if true { [DragFactor, DragCoefficient] } else"
try ForcePartials $m "f.abs() * (1.0 - panel.lift)" "f.abs() - f.abs() * panel.lift"
m=src/forces/partials/light.rs
try ForcePartials $m "let first = 2 * self.b.1.len() + 1;" "let first = 2 * self.b.1.len();"
try ForcePartials $m "let cell = first.rotate(turn);" "let cell = first.rotate(turn.map(|q| Gradient::constant(q.v)));"
try ForcePartials $m "moving + (turning - rate)" "moving"
try ForcePartials $m "let radius = if k == 0 { -radius } else { radius };" ""
try ForcePartials $m "plus(if k == 0 { edge.abs() } else { edge } / aside, -1.0)" "edge - aside"
try ForcePartials $m "plus((p - towards.scale(along)).norm() / Gradient::constant(radius), -1.0)" "plus((p - towards.scale(along)).norm(), -radius)"
m=src/forces/partials/mod.rs
try ForcePartials $m "p.dot(j) * 3.0 / r2" "p.dot(j) * (3.0 / r2.v)"
try ForcePartials $m "self.sizes.values().take(k)" "self.sizes.values().take(0)"
try ForcePartials $m "vector.normalize().rotate_back(q).scale(norm / Gradient::constant(x.at.mass))" "vector.rotate_back(q).scale(Gradient::constant(1.0 / x.at.mass))"
try ForcePartials $m "if norm.v == 0.0 {" "if false {"
try ForcePartials $m "Triple::from(turning).cross(x.v)" "Triple::from(turning).cross(x.at.v.into())"
m=src/events/driven.rs
try Event $m "if limit == Limit::Duration { fast::max(value, 0.0) } else { value }" "value"
try Event $m "self.value(limit) - old" "value - old"
try Event $m "Stop => [(Median, 0.5 * delta), (Duration, delta)]" "Stop => [(Median, delta), (Duration, delta)]"
try Event $m "let mut dates = vec![self.start, self.stop];" "let mut dates = self.dates().to_vec();"
try Event $m "threshold: 1.0e-10" "threshold: 1.0e-6"
m=src/events/live.rs
try Event $m "is_none_or(|k| k.0 != year)" "is_none()"
try Event $m "if *below { point.altitude = 0.0; }" ""
exit $missed
