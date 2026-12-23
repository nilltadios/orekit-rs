#!/usr/bin/env bash
# Shows that the comparisons of attitudes with rates, of measurements, of orbit determination, of first orbits, of collisions, of mean elements, of interpolation, of stored orbits, of almanacs, of models fitted to orbits and of two-line elements for states notice small errors: makes one at a time in the Rust code, runs
# the test, restores the file. Exit 0 only if every error is caught. tools/check-small-errors.sh Measurement tries only those for that
# test. Takes some minutes; needs a clean src/ and a built bridge (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=quick
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'git checkout -q -- src; SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1' EXIT
missed=0 only=${1:-}
try() { # test, file, text to replace (must occur once), new text
  local test=$1 cases=200; shift
  [[ $test == Estimation ]] && cases=5
  # some errors show only for many measurements, a bias of the second angle alone, or outliers
  [[ $test == Estimation && $3 =~ large|bias|is_outlier ]] && cases=8
  [[ $test == InitialOrbit ]] && cases=3000
  [[ $test == Crd ]] && cases=1000
  [[ $test == Interpolation ]] && cases=1000
  [[ -z $only || $only == "$test" ]] || return
  OLD=$2 NEW=$3 uv run python - "$1" <<'PY' || { echo "CANNOT APPLY $1: $2"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1; then echo "NO BUILD $1: $3"; missed=1
  elif result=$(tools/java.sh ${test}Parity $cases 2>&1 | tail -1); [[ $result == *"VALUES DIFFER" ]]; then echo "CAUGHT $test, $result | $1: $3"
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
m=src/orbits/smooth.rs
try Interpolation $m "1.0 / (3.0 * c * c)" "1.0 / (3.0 * (c * c))"
try Interpolation $m "- (ex * s - ey * c)," "- ex * s + ey * c,"
try Interpolation $m "self.compose(sinh(v), cosh(v))" "self.compose(sinh(v), cosh(v) * (1.0 + f64::EPSILON))"
try Interpolation $m "open + (ex * c + ey * s) }" "open + ex * c + ey * s }"
try Interpolation $m "f0 * f12" "f12 * (f0 * (1.0 + f64::EPSILON))"
try Interpolation $m "e1.value() + x.value() * x.value() / 6.0 >= 0.1" "e1.value() + x.value() * x.value() / 6.0 >= 0.4"
m=src/orbits/orbit.rs
try Interpolation $m "pow(r2, 1.5)" "r2.sqrt() * r2"
try Interpolation $m "let tolerance = mu * 1e-9;" "let tolerance = mu * 1e-7;"
try Interpolation $m ".abs() > 1e-15" ".abs() > 1e-8"
try Interpolation $m "return n * (1.0 / (1.0 - y[1] * c - y[2] * s));" "return n / (1.0 - y[1] * c - y[2] * s);"
try Interpolation $m "if h == 0.0 { sin_cos(values[4]) } else { (q[4] / h, q[3] / h) }" "sin_cos(values[4])"
try Interpolation $m "return Some(Self::accept(self.variables, self.values, self.rates, mu));" "return Some(*self);"
try Interpolation $m "if self.forced { self.angle(Anomaly::True)? }" "if self.forced { self.angle(Anomaly::True).unwrap_or_default() }"
try Interpolation $m "extra + ahead.position.scale(-mu / (r2 * r2.sqrt()))" "extra + p.scale(-mu / (r2 * r2.sqrt()))"
try Interpolation $m "if let Variables::Circular(kind) = self.variables {" "if let (Variables::Circular(kind), true) = (self.variables, dt < 0.0) {"
try Interpolation $m "(size.inverse() * self.mu).sqrt() / size" "(size.inverse() * self.mu).sqrt() * size.inverse()"
try Interpolation $m "-(r * square(v) * (1.0 / mu) - constant(2.0))" "(constant(2.0) - r * square(v) / constant(mu))"
m=src/interpolation.rs
try Interpolation $m "(self.points - 1) / 2" "self.points / 2"
try Interpolation $m "date.since(end).abs() <= self.threshold" "date.since(end).abs() < 0.0"
try Interpolation $m "a.map(|a| a * 0.5)" "a"
try Interpolation $m "orbits.iter().all(|o| o.forced)" "orbits.iter().any(|o| o.forced)"
try Interpolation $m "Variables::Circular(_) => 4..5" "Variables::Circular(_) => 0..0"
try Interpolation $m "previous[5] + o.mean_motion() * dates[i].since(dates[i - 1])" "previous[5]"
try Interpolation $m "let near = part(self.path)?;" "let near = self.path.around(states.dates, date)?;"
m=src/ccsds/turn.rs
try Interpolation $m "[inv, -2.0 * inv * d[0], -inv * r[i]]" "[inv, -inv * d[0], -inv * r[i]]"
try Interpolation $m "&fixed.rodrigues(sign, derivatives > 1)" "&fixed.rodrigues(sign, false)"
m=src/covariance/interpolation.rs
try Interpolation $m "a[i][j] * (1.0 - w) + b[i][j] * w" "a[i][j] + (b[i][j] - a[i][j]) * w"
try Interpolation $m "(k - i) / (i + 1)" "(k - i) * c / (i + 1) / c.max(1)"
try Interpolation $m "4.0 * x - 2.0 * x * x - 1.0" "1.0 - 2.0 * (1.0 - x) * (1.0 - x)"
try Interpolation $m "(5, 5) => 2.0 * c[0][5] * m" "(5, 5) => c[0][5] * m"
try Interpolation $m "2.0 * c[0][0] * m * m * 0.5" "2.0 * c[0][0] * m * m"
try Interpolation $m "Nodes { threshold: self.nodes.threshold, ..self.orbit }" "self.orbit"
m=src/covariance/mapper.rs
try Interpolation $m 'Lof::from_name("QSW")' 'Lof::from_name("TNW")'
try Interpolation $m "convert_at(&local, to," "convert_at(&local, &ahead,"
try Interpolation $m "Inertial(with_kind(to.variables)?)" "Inertial(from.variables)"
m=src/stored.rs
try Stored $m "span: (dates[0], dates[n - 1])" "span: (dates[order[0]], dates[order[n - 1]])"
try Stored $m "masses: sorted(&order, masses)" "masses: masses.to_vec()"
try Stored $m "matrices: sorted(&order, &c.matrices), ..c" "..c"
try Stored $m "first.since(date) > self.interpolator.threshold" "first.since(date) > 0.0"
try Stored $m "const BEYOND: f64 = 1.0;" "const BEYOND: f64 = 0.0;"
try Stored $m "date > self.span.1.shifted(BEYOND)" "date > self.span.1"
try Stored $m "std::array::from_fn(|i| d[i])" "[0.0; 6]"
try Stored $m "parts[i] = part;" ""
try Stored $m "p.span().0 <= date" "p.span().0 < date"
try Stored $m "self.parts[self.parts.len() - 1].span().1" "self.parts[0].span().1"
try Stored $m "((mu / a0).sqrt() / a0)" "(1.001 * (mu / a0).sqrt() / a0)"
try Stored $m "-node * tan(i0)" "node * tan(i0)"
try Stored $m "4.0 * node * e0 / open" "3.0 * node * e0 / open"
try Stored $m "date.shifted(0.001), orbit.shifted(0.001)?)?.shifted(-0.001)?" "date, *orbit)?"
try Stored $m "if date <= self.date && !self.before { return Some(*orbit); }" ""
try Stored $m "ex * s + ey * c, hx * cn" "ex * s - ey * c, hx * cn"
try Stored $m "date <= effect.date && !effect.before { s.mass_rate }" "effect.before { s.mass_rate }"
m=src/propagation/ode.rs
try Stored $m "if side(low) <= 0 { return Some(low); }" "if side(low) < 0 { return Some(low); }"
try Stored $m "if side(high) >= 0 { return Some(high); }" "if side(high) > 0 { return Some(high); }"
try Stored $m "x.round_ties_even() as usize" "half"
try Stored $m "let mut i = self.near;" "let mut i = self.pieces.len() - 1;"
try Stored $m "let before = |x: f64, y: f64| if forward { x < y } else { x > y };" "let before = |x: f64, y: f64| x < y;"
try Stored $m "(from, to, self.steps.len())" "(from, step.t1, self.steps.len())"
m=src/propagation/mod.rs
try Stored $m "r.event(event.t);" ""
try Stored $m "r.cut();" ""
m=src/orbits/orbit.rs
try Stored $m "memory: Some([[y[1], y[2], x], [d[1], d[2], rate]])" "memory: None"
try Stored $m "if is_fall(p, v) { return None; }
                let mut values" "let mut values"
m=src/analytical/glonass.rs
try Almanac $m "let flattening = 1.0 / (a * (-(e * e) + 1.0) * (1.0 / RADIUS));" "let flattening = RADIUS / (a * (-(e * e) + 1.0));"
try Almanac $m "1.0 / (period * (1.0 / (2.0 * ICD_PI)))" "(2.0 * ICD_PI) / period"
try Almanac $m "const ICD_PI: f64 = 3.14159265358979;" "const ICD_PI: f64 = PI;"
try Almanac $m "(t.v * (1.0 / mean_period)).floor()" "(t.v * (1.0 / mean_period)).trunc()"
try Almanac $m "plus(-(orbit * orbit * self.period_rate))" "plus(0.0)"
try Almanac $m "else if l.v == e.v { Second::constant(0.5 * ICD_PI) }" "else if l.v == e.v && h.v == 0.0 { Second::ZERO }"
try Almanac $m "if self.day == 27 { 1460 } else { 1461 }" "1461"
try Almanac $m "cycle as f32 + 0.5)" "cycle as f32 + 0.49)"
try Almanac $m "if (a - last).abs() <= 0.01" "if (a - last).abs() <= 0.001"
try Almanac $m "Second::combine([sa, ca], [cb, sb])" "sa * cb + ca * sb"
try Almanac $m "x.compose([t, slope, 2.0 * slope * t])" "x.compose([t, slope, slope * t])"
try Almanac $m "-1.0 / (4.5 * (c * c) * x.v)" "-1.0 / (4.5 * (c * (c * x.v)))"
try Almanac $m "open.v + x.v * x.v / 6.0 >= 0.1" "open.v + x.v * x.v / 6.0 >= 0.4"
try Almanac $m "for _ in 0..2 {
        let (s, c) = x" "for _ in 0..3 {
        let (s, c) = x"
m=src/analytical/intelsat.rs
try Almanac $m "const HALF_DEGREE: f64 = 0.0087266462;" "const HALF_DEGREE: f64 = std::f64::consts::PI / 360.0;"
try Almanac $m "* (1.0 / 86400.0)" "* (1.0 / 86400.0 * (1.0 + f64::EPSILON))"
try Almanac $m "3.0 * (rate - m1)" "3.0 * rate"
try Almanac $m "* size * 1000.0" "* (size * 1000.0)"
try Almanac $m "- c2 * (lat_c * lat_s)" "- c2 * lat_c * lat_s"
m=src/analytical/averaged.rs
try Almanac $m "(MU / (a * a * a)).sqrt()" "(MU / a).sqrt() / a"
try Almanac $m "if let Some(x) = found {" "if let (Some(x), false) = (found, true) {"
try Almanac $m ".convert(orbit.variables)?;
                let [a, ex" ".convert(o.variables)?;
                let [a, ex"
m=src/dsst/osculating.rs
try Almanac $m "for _ in 0..limit {" "for _ in 0..200 {"
m=src/analytical/mod.rs
try Almanac $m "for _ in 0..search.limit {" "for _ in 0..=search.limit {"
m=src/conversion.rs
try Conversion $m "let w = (p.velocity.norm() * p.position.norm_sq() / p.mu).sqrt();" "let w = p.velocity.norm() * p.position.norm_sq() / p.mu;"
try Conversion $m "div_ceil(self.width()).max(2)" "div_ceil(self.width()).max(3)"
try Conversion $m "places[apart * i]" "places[i.min(apart * i)]"
try Conversion $m "near[j] += 1.0;" "near[j] += 2.0;"
try Conversion $m "(a - b).abs() > self.threshold" "(a - b).abs() > 2.0 * self.threshold"
try Conversion $m "if value > self.most { self.most } else if value < self.least" "if value < self.least"
try Conversion $m "iterations: self.iterations, evaluations" "iterations: self.iterations + 1, evaluations"
try Conversion $m "orbit.variables.with_angle(Anomaly::True) };" "orbit.variables };"
try Conversion $m "const M2: f64 = 1.0 / MU;" "const M2: f64 = 2.0 / MU;"
try Conversion $m "relative: [self.tolerance / orbit.position.norm(); 7]" "relative: [0.0; 7]"
try Conversion $m "others.next().unwrap_or(field)" "others.next().unwrap_or(self.orbit.mu)"
try Conversion $m "(kind, from) = (*wanted, date);" "from = date;"
try Conversion $m "shifted(10.0)" "shifted(1.0)"
try Conversion $m "1.0 / (1u64 << 20) as f64" "1.0 / (1u64 << 21) as f64"
try Conversion $m "normalize_angle(values[i], PI)" "normalize_angle(values[i], 0.0)"
m=src/conversion/least_squares.rs
try Conversion $m "Self(self.0 * b.0.inverse())" "Self(self.0 / b.0)"
try Conversion $m "let over = |x: G, y: G| x * y.inverse();" "let over = |x: G, y: G| x / y;"
try Conversion $m "let y = ey - eps2 + eps2;" "let y = ey;"
try Conversion $m "s4 * 52.5" "s4 * 52.0"
try Conversion $m "(xs4 - yc4) * fourth" "xs4 * fourth - yc4 * fourth"
try Conversion $m "e34 * fs14 * cc * 0.3125" "e34 * fs14 * (cc * 0.3125)"
exit $missed
