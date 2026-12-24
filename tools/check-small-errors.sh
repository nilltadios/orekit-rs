#!/usr/bin/env bash
# Shows that the comparisons of frames of the planets, of two bodies and of stations, of the three-body problem, of tiles on the ground, of Walker constellations, of geometry on ellipsoids, of attitudes with rates, of measurements, of orbit determination, of first orbits, of less common forces, of collisions, of mean elements, of two-line elements for states, of what is made of GNSS observations, of how navigation satellites turn, of messages, of files that are written or in ORBEX format, of models of the Earth's environment, of relative motion, of optimal control, of orbit models with changed states and their matrices, of those with impulses and other changes at events, and of small effects on them notice small errors: makes one at a time in the Rust code, runs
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
  [[ $test == Crd || $test == Shapes ]] && cases=1000
  [[ $test == Tessellation ]] && cases=2000
  [[ $test == EphemerisFile ]] && cases=40
  [[ $test == Matrices ]] && cases=400
  [[ $test == TleMatrices ]] && cases=100
  [[ $test == GnssMatrices ]] && cases=6
  [[ $test == Covariance ]] && cases=60
  [[ $test == StateChange ]] && cases=1000
  [[ $test == Impulse ]] && cases=100
  # only an attitude of the impulse itself on an orbit made from a position and velocity shows it
  [[ $test == Impulse && $2 =~ shifted\(0.0\)|facing|"if to =="|angle\(kind\) ]] && cases=1500
  # the last digit of the position moves only a few events of these detectors
  [[ $test == Impulse && $2 =~ "self.itrf()"|"let a" ]] && cases=1500
  [[ $test == Effects ]] && cases=300
  # the last digit of a product shows only after a large change
  [[ $test == Effects && $2 =~ "sin * cos" ]] && cases=1200
  [[ $test == FlightMatrices ]] && cases=150
  [[ $test == RelativeMotion ]] && cases=4000
  [[ -z $only || $only == "$test" ]] && [[ $2 == *"$part"* ]] || return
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
try Attitude src/ellipsoid.rs "if (near - start).abs() < (far - start).abs() { near } else { far }" "near"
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
try Collision $m "REACH: f64 = 5.864" "REACH: f64 = 5.865"
try Collision $m "c[2][2] - dot(slope, cross)" "c[2][2] + dot(slope, cross)"
try Collision $m "(1.0 + steep).sqrt() + steep.sqrt()" "(1.0 + steep).sqrt() - steep.sqrt()"
try Collision $m "let slope = [dot(cross, first?), dot(cross, second?)];" "let slope = [dot(cross, second?), dot(cross, first?)];"
try Collision $m "plane[0][0].abs() >= SINGULAR && plane[1][1].abs() >= SINGULAR" "true"
try Collision $m "cross.abs() > zero" "cross.abs() > ZERO"
try Collision $m "2 * points + 1 > u64::from(evaluations)" "2 * points > u64::from(evaluations)"
try Collision $m "xx.abs() < SINGULAR ||" "xx < SINGULAR ||"
try Collision $m "[0.0 + c * x + s * y," "[c * x + s * y,"
try Collision $m "Some(EarthFrame::ItrfEquinox)" "Some(EarthFrame::Itrf)"
try Collision $m "&& !center.known" "&& center.known"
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
try Force $m "translation: origin + frame.translation, ..frame }.position(p)" "..frame }.position(origin + p)"
try Force $m "sum -= (1.0 - lit_fraction(&both)) * (both.sun * both.sun) / sun;" "sum -= (1.0 - lit_fraction(&both)) * ((both.sun * both.sun) / sun);"
try Force $m "Place::Earth => Spin { rotation: earth, rate" "Place::Earth => Spin { rotation: Rotation::IDENTITY, rate"
try Force $m "Sunlight::switch(k % 2," "Sunlight::switch(0,"
try Force $m "let behind = -along;" "let behind = -along * (1.0 + 1e-9);"
try Force $m "s.p.norm() / radius.abs() } else" "1.0 } else"
try Force $m "if a >= b && c + b <= a { return 1.0 - b2 / a2; }" ""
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
try Force $m "vector.norm() * (-1.0 / (G0 * isp))" "-vector.norm() / (G0 * isp)"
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
m=src/gnss/writer.rs
try RinexWriter $m "if value.is_sign_negative() && before == 0.0" "if value < 0.0 && before == 0.0"
try RinexWriter $m "if after >= scaling" "if after > scaling"
try RinexWriter $m "value * TENS[(308 - n) as usize]" "value / TENS[(308 + n) as usize]"
try RinexWriter $m "* 78913) >> 18" "* 78913) / 262144"
try RinexWriter $m "Self::Beidou => Scale::Beidou.offset_from_tai(date)" "Self::Beidou => Scale::Gps.offset_from_tai(date)"
try RinexWriter $m "t.date.year as i64 % 100, 2, 49" "t.date.year as i64 % 1000, 2, 49"
m=src/gnss/navigation_writer.rs
try RinexWriter $m "TimeOffset::from_f64(59.5)" "TimeOffset::from_f64(60.0)"
try RinexWriter $m "Message::Cnv3 | Message::L1nv), Item" "Message::Cnv3), Item"
try RinexWriter $m "self.w.column().max(23)" "self.w.column()"
try RinexWriter $m "|&&x| x < b.accuracy" "|&&x| x <= b.accuracy"
try RinexWriter $m "if d.orbit < 0" "if false"
try RinexWriter $m "area == \"JAPN\"" "area == \"WIDE\""
try RinexWriter $m "self.h.version > 3.045" "self.h.version > 3.055"
try RinexWriter $m "== 301.0" "== 302.0"
m=src/gnss/navigation.rs
try RinexWriter $m "5.6112694572862956e-11" "5.611269457286295e-11"
try RinexWriter $m "1.0 / PI / PI / PI]" "1.0 / PI / PI / std::f64::consts::PI]"
m=src/gnss/rinex.rs
try RinexWriter $m "0) => x as i32 as f64" "0) => rint(x) as i32 as f64"
try RinexWriter $m "b'I' => Calendar::Navic" "b'I' => Calendar::Gps"
m=src/gnss/observation_writer.rs
try RinexWriter $m "59, 999_999_950_000_000_000" "59, 999_999_960_000_000_000"
try RinexWriter $m "take_while(|e| e.date.since(first) <= SAME)" "take_while(|e| e.date == first)"
try RinexWriter $m "(i == 0 || i + 1 < lines)" "i == 0"
try RinexWriter $m "factors.sort_by_key(|s| s.system);" ""
m=src/gnss/clock_writer.rs
try RinexWriter $m "round(x / 0.001)" "(x / 0.001) as i64"
try RinexWriter $m "const SAME: f64 = 1.0e-9;" "const SAME: f64 = 2.0e-6;"
try RinexWriter $m "if r.constraint != 0.0" "if true"
m=src/troposphere/itu.rs
try EarthModels $m "-(0.00028 * 0.001) * altitude + 1.0 - 0.00266 * cos(2.0 * latitude)" "1.0 - 0.00266 * cos(2.0 * latitude) - 0.00028 * 0.001 * altitude"
try EarthModels $m "vapor * pow(high / pressure, decrease + 1.0)" "vapor * pow(pressure / high, -(decrease + 1.0))"
try EarthModels $m "nodes[row * COLUMNS][k] = nodes[(row + 1) * COLUMNS - 1][k];" ""
try EarthModels $m "at(|c| c.pressure / c.gravity) * g" "at(|c| c.pressure)"
try EarthModels $m "[(1, 0), (0, 0), (0, 1), (1, 1)].map" "[(1, 0), (0, 0), (1, 1), (0, 1)].map"
try EarthModels $m "linear_combination([k, -s], [k, s])" "1.0 - 2.0 * s * s"
try EarthModels $m "maps[(i + 1) * MAP_ROWS - 1] = maps[(i + 1) * MAP_ROWS - 2];" ""
try EarthModels $m "cos((day - 28.0)" "cos((day - 29.0)"
m=src/troposphere/tabulated.rs
try EarthModels $m "saturating_sub(2)" "saturating_sub(3)"
try EarthModels $m "w <= f64::from_bits(1)" "w < 0.0"
try EarthModels $m "[parabola(0, 0), parabola(1, 0)" "[parabola(0, 0), parabola(1, 1)"
try EarthModels $m "x[1..4].iter().filter(|&&k| k <= v)" "x[1..4].iter().filter(|&&k| k < v)"
m=src/ionosphere/vtec.rs
try EarthModels $m "n.min(self.order)" "n.min(self.order - 1)"
try EarthModels $m "let content = if content > 0.0 { content } else { 0.0 };" ""
try EarthModels $m "RADIUS: f64 = 6370000.0" "RADIUS: f64 = 6371000.0"
try EarthModels $m "r < 0.0 && -across > tan(FRAC_PI_2 + r)" "false"
try EarthModels src/troposphere/mod.rs "2.631308369336913E35" "2.6313083693369E35"
m=src/atmosphere/forecast.rs
try EarthModels $m "(old.file.year, old.file.month) < (made.year, made.month)" "(old.file.year, old.file.month) > (made.year, made.month)"
try EarthModels $m "if month > 6 {" "if month > 7 {"
try EarthModels $m "/ (x(b.start) - x(a.start))) + a.flux" "/ b.start.since(a.start)) + b.flux"
try EarthModels $m "date.since(a.start) < b.start.since(date)" "date.since(a.start) < 1.3e6"
try EarthModels $m "sum / 81.0" "sum * (1.0 / 81.0)"
m=src/relative/mod.rs
try RelativeMotion $m "6.0 * (s - nt)" "6.0 * s - 6.0 * nt"
try RelativeMotion $m "(1.0 / n) * (4.0 * s - 3.0 * nt)" "(4.0 * s - 3.0 * nt) / n"
try RelativeMotion $m "3.0 * r * r * j" "3.0 * (r * r) * j"
try RelativeMotion $m "3.0 * e * s0 * (1.0 / r0 + 1.0 / (r0 * r0))" "3.0 * e * s0 * (1.0 + 1.0 / r0) / r0"
try RelativeMotion $m "row.map(|x| x * (1.0 / (1.0 - e * e)))" "row.map(|x| x / (1.0 - e * e))"
try RelativeMotion $m "product(&after, &product(&self.plane, &before))" "product(&product(&after, &self.plane), &before)"
try RelativeMotion $m "+ v.scale(1.0 / (k2 * r0))" "+ v.scale(1.0 / k2 / r0)"
try RelativeMotion $m "let turn = sin(nu - nu0);" "let turn = sin(nu) * cos(nu0) - cos(nu) * sin(nu0);"
try RelativeMotion $m "if turn == 0.0 || determinant == 0.0 { return None; }" ""
try RelativeMotion $m "if mu_a > 0.0 {" "if true {"
try RelativeMotion $m "Theory::YamanakaAnkersen => target.true_anomaly() };" "Theory::YamanakaAnkersen => self.target };"
try RelativeMotion $m "before = arriving;" "before = leaving;"
try RelativeMotion $m "let last = targets[1].keplerian()?;" "let last = targets[0].keplerian()?;"
try RelativeMotion src/lof.rs "c.value() == 0.0) {" "c.value() == 7.0) {"
m=src/relative/paths.rs
try RelativeMotion $m "first.position + hop.scale(i as f64)" "last.position - hop.scale(steps - i as f64)"
try RelativeMotion $m "if self.retrograde { places.reverse(); }" "if self.retrograde { places[1..].reverse(); }"
try RelativeMotion $m "w.date.shifted(i as f64 * self.period)" "w.date.shifted((i + 1) as f64 * self.period)"
try RelativeMotion $m "Vector3::PLUS_J.scale(-self.radius * c)" "Vector3::PLUS_J.scale(self.radius * c)"
try RelativeMotion $m "&& self.turn.abs() >= self.maneuver.abs()" "&& self.turn.abs() > 1.05 * self.maneuver.abs()"
try RelativeMotion $m "-c - 1.5 * a * s" "-c - a * s"
try RelativeMotion $m "0.06640133543139791" "0.0664013354313979"
try RelativeMotion $m ".apply(velocity).scale(1.0 / sin_cos(inclination).1)" ".apply(velocity.scale(1.0 / sin_cos(inclination).1))"
try RelativeMotion $m "quadrant < 1.5 * PI" "quadrant < 1.4 * PI"
try RelativeMotion $m "2.0 * b / (2.0 * target.a)" "b / target.a * 1.0000000000000002"
try RelativeMotion $m "+ along / target.a" "+ along / (target.a - drift)"
m=src/control/mod.rs
try Control $m "limited = |f: T| if f.value() < most" "limited = |f: T| if f.value() < 0.99 * most"
try Control $m "if f.value() > most { T::constant(most) }" "if f.value() > most { f }"
try Control $m "/ (twice + gain + (gain.square() + twice.square()).sqrt())" "/ (twice + (gain + (gain.square() + twice.square()).sqrt()))"
try Control $m "Push::Full => (m.under(most), T::constant(most))" "Push::Full => (T::constant(most) * m.inverse() * 1.0000000000000002, T::constant(most))"
try Control $m "along.norm() * f / m.square()" "along.norm() * (f / m.square())"
try Control $m "if self.with_mass() { gain - y[13]" "if self.with_mass() { gain + y[13]"
try Control $m "let last = if T::PLAIN {" "let last = if false {"
try Control $m "pull = pull + newtonian(p - body, along, gm);" "pull = pull + newtonian(p, along, gm);"
try Control $m "if plain { 3.0 * self.j2 * mu } else { self.j2 * mu * 3.0 }" "3.0 * mu * self.j2"
try Control $m "turn([-q0, q1, q2, q3], a)" "turn([q0, q1, q2, q3], a)"
try Control $m "c * (c * thrust / 2.0 - 1.0)" "c * (c / 2.0 - 1.0)"
try Control $m "h -= y[13] * self.flow()" "h += y[13] * self.flow()"
try Control $m "const CONTROLLED: usize = 7;" "const CONTROLLED: usize = 14;"
try Control $m "        ends.push(outcome.t);
" ""
try Control src/control/jet.rs "self.compose(v, -v.square()) * c" "self.compose(v * c, -v.square() * c)"
try Control src/control/jet.rs "- self.v * b.d[i]) * square" "- self.v * b.d[i]) * inverse * inverse"
m=src/control/shooting.rs
try Control $m "for iteration in 1..self.max_iterations" "for iteration in 1..=self.max_iterations"
try Control $m "fly(current, iteration)?" "fly(next, iteration)?"
try Control $m "-self.start.since(self.start.shifted(t))" "t"
try Control $m "* self.scales[i] * self.factor.abs()" "* (self.scales[i] * self.factor.abs())"
try Control $m "0.4776625364382644" "0.47766253643826434"
try Control $m "let dt = if t > 0.0" "let dt = if t >= 0.0"
try Control $m "Gradient::<M> { v: 1.0," "Gradient::<M> { v: 0.0,"
try Control $m "before[i].v - after[i].v" "after[i].v - before[i].v"
try Control $m "- value).abs() < 1e-10" "- value).abs() < -1.0"
try Control $m "a[max][col].abs() < threshold" "a[max][col].abs() < 1e5 * threshold"
try Control $m "row >= col && sum.abs() > largest" "row >= col && row == col"
m=src/control/corrector.rs
try Control $m "c.abs() <= self.tolerance" "c.abs() <= 2.0 * self.tolerance"
try Control $m "multiply(&multiply(&elements(variables.jacobian(&y, forces.mu))?, &matrix), &jacobian)" "multiply(&elements(variables.jacobian(&y, forces.mu))?, &multiply(&matrix, &jacobian))"
try Control $m "velocity = Vector3::new(x, y, z) + velocity;" "velocity = Vector3::new(x, y, z).scale(0.999) + velocity;"
m=src/bodies/poles.rs
try BodyFrames $m "Self { v: seconds, d: 1.0, dd: 0.0 } * (1.0 / unit)" "Self { v: seconds / unit, d: 1.0 / unit, dd: 0.0 }"
try BodyFrames $m "normalize(pole)], T::root)" "normalize(pole)], T::sqrt)"
try BodyFrames $m "normalize(cross(y, pole))" "normalize(cross(y, normalize(pole)))"
try BodyFrames $m "(E[12], -0.0044)" "(E[12], -0.0043)"
try BodyFrames $m "(d * -1.4e-12 + 13.17635815)" "13.17635815"
try BodyFrames $m "(later - now) / 10.0" "(later - now) * 0.1"
m=src/bodies/frames.rs
try BodyFrames $m "STAY, rotation: quaternion(equator::<f64>(center, at))" "STAY, rotation: DualRotation(equator::<Dual>(center, at)).now()"
try BodyFrames $m "self.earth_moon_ratio * self.gm(Body::Moon)" "self.gm(Body::EarthMoon) - self.gm(Body::Moon)"
try BodyFrames src/bodies.rs "unit *= scale; v" "unit *= scale * (1.0 + f64::EPSILON); v"
try BodyFrames src/bodies/moon.rs "481267.88088 * tt - 1.3972 * tt" "(481267.88088 - 1.3972) * tt"
try BodyFrames src/frames/transform.rs "[1.0, 2.0, 1.0, 1.0]" "[1.0, 1.0, 1.0, 1.0]"
m=src/ellipsoid/ellipse.rs
try Shapes $m "(root - beta) / alpha" "(root - beta) * (1.0 / alpha)"
try Shapes $m "+ ratio_rate * along" ""
try Shapes $m "let sideways = center_rate[0] * tangent[1] - center_rate[1] * tangent[0];" "let sideways = 0.0;"
m=src/ellipsoid/triaxial.rs
try Shapes $m "(tan2 * cos2, tangent" "(1.0 - cos2, tangent"
try Shapes $m "p.distance(outside) <= q" "p.distance(outside) >= q"
m=src/ellipsoid/lines.rs
try Shapes $m "let second = c / (a * first);" "let second = (b + s) / a;"
try Shapes $m "r * meridian.b / meridian.a," "r * (meridian.b / meridian.a),"
try Shapes $m "missing.abs() <= 1.0e-6" "missing.abs() <= 1.0e-5"
try Shapes $m "0.0, 1.0, 1e-14, 1000" "0.0, 1.0, 1e-10, 1000"
m=src/ellipsoid/loxodrome.rs
try Shapes $m "c.abs() < 1e-6" "c.abs() < 1e-9"
try Shapes $m "const THRESHOLD: f64 = 1e-6;" "const THRESHOLD: f64 = 1e-9;"
try Shapes $m "body.isometric_latitude(latitude) - body.isometric_latitude(from)" "body.isometric_latitude(self.end.latitude) - body.isometric_latitude(from)"
try Shapes src/math/line.rs "(point - self.origin).dot(self.direction)" "point.dot(self.direction)"
m=src/bodies/pairs.rs
try LocalFrames $m "ratio / (d * d) + square - (1.0 + ratio)" "square + ratio / (d * d) - (ratio + 1.000001)"
try LocalFrames $m "0.01 * distance, STEPS" "0.02 * distance, STEPS"
try LocalFrames $m "absolute: 1e-3, relative: 1e-14" "absolute: 1e-2, relative: 1e-14"
try LocalFrames $m "Rotation::aligning([p, v]" "Rotation::aligning([p, v.normalize()]"
try LocalFrames $m "[(-s).atan2(c), middle" "[(-s).atan2(c * 1.000000000000001), middle"
try LocalFrames $m "Second::vector(v, a, keplerian_jerk(p, v, a))" "Second::vector(v, a, Vector3::ZERO)"
try LocalFrames $m "p.cross(v)], [Vector3::PLUS_I" "p.cross(v).normalize()], [Vector3::PLUS_I"
try LocalFrames src/bodies/frames.rs "BodyAxes::L2(other) => self.libration_step(center, other, true, at)" "BodyAxes::L2(other) => self.libration_step(center, other, false, at)"
try LocalFrames src/magnetic.rs "p.norm() - Ellipsoid::WGS84.radius" "p.norm() - 6378136.6"
try LocalFrames src/ground.rs "velocity: Vector3::ZERO, spin: self.at_rest().spin })" "velocity: Vector3::PLUS_I, spin: self.at_rest().spin })"
m=src/ground.rs
try Shapes $m "Geodetic::normalized(g.latitude, g.longitude, g.altitude)" "g"
try Shapes $m "const CLOSE: f64 = 0.001;" "const CLOSE: f64 = 0.0001;"
try Shapes $m "self.range * ce * sa" "self.range * (ce * sa)"
m=src/three_body.rs
try ThreeBody $m "-(1.0 + 5.0 * mu / 12.0)" "-(1.0 + 7.0 * mu / 12.0)"
try ThreeBody $m "x2 - (1.0 - mu), -mu" "x2 - 1.0 + mu, -mu"
try ThreeBody $m "(ephemeris.gm_of(larger) / distance).sqrt()" "((ephemeris.gm_of(larger) + ephemeris.gm_of(smaller)) / distance).sqrt()"
m=src/three_body/motion.rs
try ThreeBody $m "ddr = (1.0 - dr[i] * dr[i]) / r" "ddr = 1.0 / r - dr[i] * dr[i] / r"
try ThreeBody $m "- slope[j] * dr[i] - slope[i] * dr[j]" "- slope[i] * dr[j] - slope[j] * dr[i]"
try ThreeBody $m "by([xy, y2, yz]) + -2.0 * column[3]" "by([xy, y2, yz]) + 2.0 * column[3]"
try ThreeBody $m "threshold: 1e-10" "threshold: 1e-9"
m=src/three_body/richardson.rs
try ThreeBody $m "(2.0 * c3 * (2.0 * a23" "(3.0 * c3 * (2.0 * a23"
try ThreeBody $m "x + 1.0 - self.mu + self.side" "x + (1.0 - self.mu) + self.side"
try ThreeBody $m "let ax = width / (self.gamma * self.distance) / self.k;" "let ax = width / (self.gamma * self.distance * self.k);"
m=src/three_body/orbits.rs
try ThreeBody $m "phi[3][4] - ay * phi[1][4] / vy" "phi[3][4] - ax * phi[1][4] / vy"
try ThreeBody $m "missing[0].abs() <= 1e-8 && missing[1]" "missing[0].abs() <= 1e-8 || missing[1]"
try ThreeBody $m "MASS: f64 = 1000.0" "MASS: f64 = 999.0"
m=src/three_body/shooting.rs
try ThreeBody $m "all.sort_by_key(|(key, _)| key % size);" "all.sort_by_key(|(key, _)| *key);"
try ThreeBody $m "rows * columns > 4096" "rows * columns > 8192"
try ThreeBody $m "free[first + i]" "free[free.len() - if first == 0 { free.len() } else { 6 } + i]"
m=src/math/eigen.rs
try ThreeBody $m "-0.4375 * s * s)" "-0.4375 * (s * s))"
try ThreeBody $m "if t[idx][l].abs() > t[l][idx].abs()" "if t[idx][l].abs() >= t[l][idx].abs()"
try ThreeBody $m "HALF_ULP * norm * (w.abs()" "f64::EPSILON * norm * (w.abs()"
try ThreeBody src/propagation/ode.rs "if stop { slope = track.step.rates(te); }" ""
m=src/math/sphere.rs
try Tessellation $m "(normalize_angle(limits[j], a) - a).abs() > tolerance" "(normalize_angle(limits[j], a) - a).abs() > 0.0"
try Tessellation $m "[low, (low + width) - low]" "[low, PI]"
m=src/math/sphere/polygon.rs
try Tessellation $m "circle.offset(p.vector).abs() <= tolerance" "circle.offset(p.vector).abs() <= 0.0"
try Tessellation $m "if to - done > tolerance {" "if to - done > 1e6 * tolerance {"
try Tessellation $m "if n <= 3 {" "if n <= 4 {"
m=src/tessellation/aiming.rs
try Tessellation $m "Vector3::combine([3.0 * moment.dot(r), -1.0], [r, *moment])" "r.scale(3.0 * moment.dot(r)) - *moment"
try Tessellation $m "low.saturating_sub(1).min(samples.len() - 4)" "low.min(samples.len() - 4)"
try Tessellation $m "return if self.retrograde" "return if !self.retrograde"
m=src/tessellation/mesh.rs
try Tessellation $m "if c != 0 { c -= c.signum(); } else { l -= l.signum(); }" "if l != 0 { l -= l.signum(); } else { c -= c.signum(); }"
try Tessellation $m "Vector3::combine([1.0, c, s / angle], [center, radius, motion])" "center + radius.scale(c) + motion.scale(s / angle)"
try Tessellation $m "if self.nodes.len() >= other.nodes.len()" "if self.nodes.len() < other.nodes.len()"
m=src/tessellation.rs
try Tessellation $m "(&mut d, 3, 2, -0.5, 0.5)" "(&mut d, 3, 3, -0.5, 0.5)"
try Tessellation $m "low - (extra + 1) / 2" "low - extra / 2"
try Tessellation $m "count > best.1" "count >= best.1"
m=src/orbits/walker.rs
try Walker $m "* period / f64::from(self.total)" "* (period / f64::from(self.total))"
try Walker $m "spread * f64::from(to.plane.wrapping_sub(from.plane)) / f64::from(self.planes)" "spread / f64::from(self.planes) * f64::from(to.plane.wrapping_sub(from.plane))"
try Walker $m "Pattern::Star => PI" "Pattern::Star => 2.0 * PI"
try Walker src/orbits.rs "let (p, v) = k.position_velocity(mu);
        Some((k, [p, v]))" "Some((k, [p, v]))"
m=src/analytical/partials/mod.rs
try Matrices $m "tolerance: 1.0e-13, .." "tolerance: 1.0e-11, .."
try Matrices $m "if date != last {" "if date != last || date == start.date {"
try Matrices $m "let Some([p, v]) = state(dt) else { (*out, rows) = ([[f64::NAN; N]; 6], [[0.0; N]; 6]); continue };" "let Some([p, v]) = state(dt) else { *out = [[f64::NAN; N]; 6]; continue };"
try Matrices $m "fn over_plain(self, b: f64) -> Self { self * (1.0 / b) }" "fn over_plain(self, b: f64) -> Self { Self(self.0 / b) }"
try Matrices $m "Self(self.0 * b.0.inverse())" "Self(self.0 / b.0)"
try Matrices $m "if N == 7 { Gradient::variable(6, m2) } else { number(m2) }" "number(m2)"
try Matrices $m "let (s, c) = if h.v == 0.0 { node.sin_cos() } else { (hy / h, hx / h) };" "let (s, c) = node.sin_cos();"
try Matrices $m "let sigma = p.dot(v) / mu.sqrt();" "let sigma = p.dot(v) * mu.sqrt().inverse();"
try Matrices src/orbits/smooth.rs "const LARGEST: f64 = 1.0e3;" "const LARGEST: f64 = 1.0e2;"
m=src/analytical/partials/brouwer_lyddane.rs
try Matrices $m "let w22 = over(open * ecf.plus(2.0), n2);" "let w22 = open * ecf.plus(2.0) / n2;"
try Matrices $m "if self.i_long[0].v.is_finite() { i1 = i1 + c2g * self.i_long[0]; }" "i1 = i1 + c2g * self.i_long[0];"
try Matrices $m ".at_most(MAX_ECCENTRICITY)" ""
try Matrices $m ".at_least(0.0)" ""
try Matrices $m "(self.rates[0] + one) * turn" "(self.rates[0] * turn + turn)"
m=src/analytical/partials/eckstein_hechler.rs
try Matrices $m "shift.v.v.abs() > 1.0e-12" "shift.v.v.abs() > 1.0e-9"
m=src/analytical/partials/moving.rs
try Matrices $m "Self { v: self.v * b.v, d: T::combine([self.d, self.v], [b.v, b.d]) }" "Self { v: self.v * b.v, d: self.d * b.v + self.v * b.d }"
try Matrices $m "d: self.d.over(s * 2.0)" "d: self.d.over(s)"
m=src/tle/partials/mod.rs
try TleMatrices $m "let ratio = (n * 60.0).inverse() * XKE;" "let ratio = number(XKE) / (n * 60.0);"
try TleMatrices $m "Gradient::variable(6, tle.bstar)" "number(tle.bstar)"
try TleMatrices $m "((a.inverse() * number(MU)).sqrt() / a" "((number(MU) / a).sqrt() / a"
try TleMatrices $m "perigee.v <= 98.0 { number(20.0) }" "perigee.v <= 98.0 { perigee.plus(-78.0) }"
try TleMatrices $m "perigee.v < 220.0" "perigee.v < 219.5"
try TleMatrices $m "slope * psisq.v, 3.5 * slope" "slope * psisq.v, 3.5 * psisq.v * psisq.v * psisq.v.sqrt()"
try TleMatrices $m "e.v < 1e-6 { number(1e-6) }" "e.v < 1e-6 { e }"
try TleMatrices $m "tempa - h.d2 * t2 - h.d3 * t3" "tempa - (h.d2 * t2 + h.d3 * t3)"
try TleMatrices $m "c1 * 12.0 * d3" "c1 * 12.001 * d3"
try TleMatrices $m "root * (esin / r) * XKE" "root * esin / r * XKE"
try TleMatrices $m "f.v.abs() < 1e-12" "f.v.abs() < 1e-13"
m=src/tle/partials/deep.rs
try TleMatrices $m "beta0.inverse() * (s3 * -0.5)" "s3 * -0.5 / beta0"
try TleMatrices $m "c.1 * 3.0" "c.1 * 3.0000000001"
try TleMatrices $m "(2.0 * 1.7891679E-6), base" "1.7891679E-6, base"
try TleMatrices $m "let g201 = (-e.plus(-0.64)" "let g201 = (-(e.plus(-0.64) * 1.0000001)"
try TleMatrices $m "d1 * xldot * half_sq" "d1 * half_sq"
try TleMatrices $m "s.xinc.v.abs() >= 0.2" "s.xinc.v.abs() >= 0.1"
try TleMatrices $m "-s.xnode * sinis * pinc" "s.xnode * sinis * pinc"
try TleMatrices $m "t > cur.time || cur.time < 0.0" "t > 0.0 || cur.time < 0.0"
try TleMatrices $m "omgdot: c.omgdot, d:" "omgdot: number(c.omgdot.v), d:"
m=src/analytical/partials/moving.rs
try GnssMatrices $m "* (inverse * inverse) }" "* inverse * inverse }"
m=src/gnss/partials.rs
try GnssMatrices $m "if N == 6 { number(v) } else { Gradient::variable(6 + i, v) });
    rows(" "number(v));
    rows("
try GnssMatrices $m "let there = down.map_or(to_earth, |down| down.inverse().then(&to_earth));" "let there = to_earth;"
try GnssMatrices $m "shift(node - time * earth_rate)" "shift(node - T::constant(time.value()) * earth_rate)"
try GnssMatrices $m "(size.inverse() * mu).sqrt().over(size)" "(T::constant(mu).over(size)).sqrt().over(size)"
try GnssMatrices $m "T::combine([wy, -wz], [z, y])" "wy * z - wz * y"
try GnssMatrices $m "factor *= 0.5;" "factor *= 0.25;"
try GnssMatrices $m "length(&rest[..3]) < 1.0e-6" "length(&rest[..3]) < 1.0e-3"
try GnssMatrices $m "(latitude.v - last.v).abs() <= 1.0e-12" "(latitude.v - last.v).abs() <= 1.0e-6"
try GnssMatrices $m "if ex > ey + 27 { return size(x); }" ""
try GnssMatrices $m "a.v.abs() <= 1.0e-12 { return None; }" "a.v.abs() <= 1.0e-18 { return None; }"
try GnssMatrices $m "(c2 * ic + s2 * is)" "(c2 * ic + s2 * is) * 1.001"
try GnssMatrices $m "(self.d[i] * b.v - self.v * b.d[i]) * square" "self.d[i] * inverse - self.v * b.d[i] * square"
try GnssMatrices $m "[x.d[i], x.v, y.d[i], y.v]" "[x.d[i], x.v, y.d[i], x.v]"
try GnssMatrices $m "self.chain(s, (s + s).inverse())" "self.chain(s, s.inverse())"
m=src/analytical/partials/mod.rs
try GnssMatrices $m "if date != last {" "if date != last || date == start.date {"
m=src/covariance/along.rs
try Covariance $m "(Own::Cartesian(Some(q)), Variables::Equinoctial(kind)) => converted(q, mu, kind)," "(Own::Cartesian(Some(_)), Variables::Equinoctial(_)) => variables.jacobian_from_cartesian(p, v, mu)?,"
try Covariance $m "Vector3::PLUS_K.angle(self.position.cross(self.velocity))" "2.0 * q.hx.hypot(q.hy).atan()"
try Covariance $m "check(&k).ok()?;" ""
try Covariance $m "orbit.convert(&orbit.convert(&propagate(&first?, transition), CARTESIAN, r.about)?, r.about, r.to)" "orbit.convert(&propagate(&first?, transition), CARTESIAN, r.to)"
try Covariance $m "Own::Keplerian(Keplerian::from_state(p, v, mu, Anomaly::Eccentric)?)" "Own::Cartesian(None)"
try Covariance $m "converted(Equinoctial::from_keplerian(&k, Anomaly::True), mu, kind)" "variables.jacobian_from_cartesian(p, v, mu)?"
try Covariance $m "Orbit::of(k, Own::Keplerian(k), field.mu)" "Orbit::of(k, Own::Keplerian(k), start.mu)"
try Covariance $m "let c = c.shifted(mu, dt);" "let c = c.shifted(mu, dt * (1.0 + f64::EPSILON));"
try Covariance $m "Orbit::cartesian(p, v, tle::MU)" "Orbit::cartesian(p, v, 3.986004418e14)"
try Covariance $m "(Own::Circular(c), Variables::Circular(kind)) => c.jacobian(kind, mu, p, v).matrix()," ""
m=src/orbits/circular.rs
try Covariance $m "let i = 2.0 * atan((q.hx * q.hx + q.hy * q.hy).sqrt());" "let i = 2.0 * atan(q.hx.hypot(q.hy)) * (1.0 + f64::EPSILON);"
try Covariance $m "Self { longitude: c.angle(Anomaly::True) + c.node, kind: Anomaly::True," "Self { longitude: c.angle(Anomaly::Mean) + c.node, kind: Anomaly::Mean,"
m=src/analytical/flight.rs
try StateChange $m "partition_point(|l| l.0 <= date)" "partition_point(|l| l.0 < date)"
try StateChange $m "if self.later.get(k).is_none_or(|l| l.0 != date)" "if true"
try StateChange $m "else if k == 0 { self.first = value; } else { self.later[k - 1].1 = value; }" "else { self.first = value; }"
try StateChange $m "if forward { self.later[k].1 = value; }" "if forward { self.later[k].1 = value; self.later.truncate(k + 1); }"
try StateChange $m "values[5] = orbit.angle(Anomaly::Mean)?.0; }" "values[5] = orbit.angle(Anomaly::Eccentric)?.0; }"
try StateChange $m "let orbit = mean_angle(orbit, *mu)" "let orbit = mean_angle(orbit, orbit.mu)"
try StateChange $m "Theory::Kepler(_) => Path::Kepler(date, *orbit)," "Theory::Kepler(mu) => Path::Kepler(date, mean_angle(orbit, *mu).ok_or(Rejected::NotElliptic)?),"
try StateChange $m "BrouwerLyddane::from_osculating(date, k, orbit.mu, field" "BrouwerLyddane::from_osculating(date, k, field.mu, field"
try StateChange $m "keplerian(orbit)?, equinoctial, orbit.mu, field" "keplerian(orbit)?, equinoctial, field.mu, field"
try StateChange $m "x, orbit.mu).and_then(|o| o.convert(orbit.variables));" "x, orbit.mu);"
try StateChange $m "Theory::Navigation(..) => return self.reset_initial(state, earth)," "Theory::Navigation(..) => Path::Whole,"
try StateChange $m "a > 0.0 || o.angle(Anomaly::Mean)" "a.abs() > 0.0 || o.angle(Anomaly::Mean)"
m=src/gnss/refit.rs
try StateChange $m "message.elements = first_guess(&message, p, v, orbit.mu);" ""
try StateChange $m "Self { message, mu: orbit.mu };" "Self { message, mu: self.mu };"
try StateChange $m "earth.gcrf_to_itrf(self.message.toe.date, None)" "earth.gcrf_to_itrf(date, None)"
try StateChange $m "length(&rest[..3]) < 1.0e-6 && length(&rest[3..]) < 1.0e-9" "length(&rest[..3]) < 1.0e-6"
try StateChange $m "if step.iter().any(|d| d.abs() <= 1.0e-12) { return Err(Rejected::Singular); }" "return Err(Rejected::Singular);"
try StateChange $m "factor *= 0.5" "factor *= 0.25"
try StateChange $m "i - (c2 * ic + s2 * is)" "i - c2 * ic + s2 * is"
try StateChange $m "+ message.system.earth_rate() * message.toe.seconds" ""
try StateChange $m "if mismatched(message.elements[0], message.elements[1]) { return Err(Rejected::ConicMismatch); }" "if mismatched(message.elements[0], message.elements[1]) { message.elements = [f64::NAN; 6]; }"
try StateChange src/ffi/flights.rs "if !self.position.x.is_nan()" "if false"
m=src/events/flying.rs
try Impulse $m "Self::Restart => Some(*old)," "Self::Restart => return None,"
try Impulse $m "(-delta_v, -1.0)" "(delta_v, 1.0)"
try Impulse $m "exp(-sign * cost.of(delta_v) / (G0 * isp))" "exp(-cost.of(delta_v) / (G0 * isp))"
try Impulse $m "mass: old.mass + mass, " ""
try Impulse $m "rotation.apply_inverse(delta_v)" "rotation.apply(delta_v)"
try Impulse $m "frozen: true, " ""
try Impulse $m "at: Place::from(&orbit.shifted(0.0)?), " ""
try Impulse $m "        self.recent = [const { None }; 4];
" ""
try Impulse $m "for l in &mut self.live { l.restart(); }" ""
try Impulse $m "self.flight.reset_from(&new, self.forward," "self.flight.reset_from(&new, true,"
try Impulse $m "Self { p: from_elements, " "Self { p, "
try Impulse $m "(from_elements != p).then_some(p)" "None"
try Impulse $m "flight.start = end.date;" ""
try Impulse $m "action == Action::Stop && self.watches[event].effect.is_some()" "self.watches[event].effect.is_some()"
try Impulse $m "from = self.change(last, effect).ok_or(Lost(date))?;" "from = self.change(last, effect).ok_or(Lost(date))?.shifted(0.001);"
m=src/analytical/flight.rs
try Impulse $m "values[i] = normalize_angle(values[i], self.values[i]);" ""
try Impulse $m "values[5] = normalize_angle(values[5], self.angle(kind)?.0);" ""
try Impulse $m "values[5] = normalize_angle(values[5], self.angle(kind)?.0);" "if values[1] < 1.0 { values[5] = normalize_angle(values[5], self.angle(kind)?.0); }"
m=src/events/scene.rs
try Impulse $m "        let (p, v) = self.at.motion();
        if to ==" "        let (p, v) = (self.at.p, self.at.v);
        if to =="
try Impulse $m "self.facing.unwrap_or_else(|| self.at.motion());" "self.facing.unwrap_or((self.at.p, self.at.v));"
try Impulse $m "        let (p, v) = self.at.motion();
        self.itrf()" "        let (p, v) = (self.at.p, self.at.v);
        self.itrf()"
m=src/events/measures.rs
try Impulse $m "let (p, v) = s.at.motion();
                let (p, v) = s.station_motion" "let (p, v) = (s.at.p, s.at.v);
                let (p, v) = s.station_motion"
try Impulse $m "let (p, v) = s.at.motion();
                let a" "let (p, v) = (s.at.p, s.at.v);
                let a"
f=src/analytical/flight.rs
try FlightMatrices $f "self.given = given(&orbit);" "self.given = given(&orbit).map(|s| Start { mu: s.mu * (1.0 + 1e-15), ..s });"
try FlightMatrices $f "{ self.given = given(orbit); Path::Whole }" "Path::Whole,"
try FlightMatrices $f "(self.start, self.given) = (if self.effects.is_some() { start } else { date }, given(orbit));" "self.start = date;"
try FlightMatrices $f "self.legs.change(date, Leg { path, mass }, forward);" "self.legs.change(date, Leg { path, mass }, forward); self.given = Some(Start { date, position: orbit.position, velocity: orbit.velocity, mu: orbit.mu });"
f=src/analytical/flight/matrices.rs
try FlightMatrices $f "brouwer_lyddane(field, *m2, start" "brouwer_lyddane(field, 0.0, start"
try FlightMatrices $f "matrices_from(start, model.tle().bstar" "matrices_from(start, 0.0"
try FlightMatrices $f "to_date_time(start.date)" "to_date_time(model.tle().epoch)"
f=src/gnss/partials.rs
try FlightMatrices $f "message.states_with(mu, Lanes([0.0]))" "message.states_with(message.system.mu(), Lanes([0.0]))"
try FlightMatrices $f "first_guess(message, mu, target)" "first_guess(message, message.system.mu(), target)"
try FlightMatrices $f "elements(message, mu, start.state" "elements(message, message.system.mu(), start.state"
try FlightMatrices $f "let mu = number(mu);" "let mu = number(message.system.mu());"
try FlightMatrices $f "fixed_by(mu, message, elements, &corrections, dt)" "fixed_by(message.system.mu(), message, elements, &corrections, dt)"
try FlightMatrices $f "if mismatched(elements[0].v, elements[1].v) { return" "if elements[1].v >= 1.0 { return"
try FlightMatrices $f "fixed_by(mu, message, variables" "fixed_by(message.system.mu(), message, variables"
try FlightMatrices src/tle/partials/mod.rs "matrices_from(&Start { date: tle.epoch, position, velocity, mu: MU }, tle.bstar" "matrices_from(&Start { date: tle.epoch, position, velocity, mu: MU }, -tle.bstar"
f=src/analytical/flight/effects.rs
try Effects $f "if e < 0.9 {" "if e < 0.8 {"
try Effects $f "x * delta_v.x + y * delta_v.y + z * delta_v.z" "delta_v.dot(Vector3::new(x, y, z)) * (1.0 + 2e-16)"
try Effects $f "slope: -1.5 * (orbit.mu / a).sqrt() / (a * a)" "slope: -1.5 * (orbit.mu / a).sqrt() / a / a"
try Effects $f "orbit.convert(elements)?.jacobian(elements)?" "orbit.jacobian(elements)?"
try Effects $f "if state.date <= self.date { return" "if state.date < self.date { return"
try Effects $f "change[5] += self.slope * change[0] * state.date.since(self.date);" "change[5] += self.slope * (change[0] * state.date.since(self.date));"
try Effects $f "if let Some((angle, _)) = orbit.angle(Anomaly::Mean) { values[5] = angle; }" ""
try Effects $f "mass: self.mass_ratio * state.mass" "mass: state.mass"
try Effects $f "(mu / a0).sqrt() / a0) * j2" "(without.mu / a0).sqrt() / a0) * j2"
try Effects $f "4.0 - 5.0 * sin * sin" "4.0 - 5.0 * (sin * sin)"
try Effects $f "-node * tan(i0)" "-node * sin / cos"
try Effects $f "-7.5 * c * sin * cos" "-7.5 * c * (sin * cos)"
try Effects $f "&effect.apply(&later)?.orbit.shifted(-0.001)?" "&effect.apply(&later)?.orbit"
try Effects $f "state.date.shifted(0.001)" "state.date"
try Effects $f "if date <= self.date && !self.before" "if date <= self.date"
try Effects $f "let turn = (self.perigee_rate + self.node_rate) * dt;" "let turn = self.perigee_rate * dt + self.node_rate * dt;"
try Effects $f "o.angle(Anomaly::True)?.0 + turn" "o.values[5] + turn"
f=src/analytical/flight.rs
try Effects $f "Self { start: self.initial_date(), effects" "Self { effects"
try Effects $f "self.start = if self.effects.is_some() { start } else if" "self.start = if"
try Effects $f "(self.start, self.given) = (if self.effects.is_some() { start } else { date }," "(self.start, self.given) = (date,"
try Effects $f "facing: Some((plain.orbit.position, plain.orbit.velocity))" "facing: None"
try Effects $f "parts.iter().rev().min_by_key" "parts.iter().min_by_key"
try Effects $f "if dates[0] >= last[0]" "if dates[0] > last[0]"
try Effects $f "spans.change(dates[0], flight.clone(), true);" "spans.change(dates[1], flight.clone(), true);"
try Effects src/events/flying.rs "facing: None, at: Place" "at: Place"
try Effects src/ffi/flights.rs "if !self.equinoctial[0][0].is_nan()" "if false"
try Effects src/orbits/orbit.rs "&& Keplerian::new(values, Anomaly::Mean).angle(Anomaly::True).is_nan()" "&& false"
exit $missed
