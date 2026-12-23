#!/usr/bin/env bash
# Shows that the comparisons of frames of the planets, of two bodies and of stations, of the three-body problem, of tiles on the ground, of Walker constellations, of geometry on ellipsoids, of attitudes with rates, of measurements, of orbit determination, of first orbits, of collisions, of mean elements and of two-line elements for states notice small errors: makes one at a time in the Rust code, runs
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
  [[ $test == Crd || $test == Shapes ]] && cases=1000
  [[ $test == Tessellation ]] && cases=2000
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
try BodyFrames src/bodies.rs "a.map(|a| a * (scale * scale))" "a.map(|a| a * scale * scale)"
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
exit $missed
