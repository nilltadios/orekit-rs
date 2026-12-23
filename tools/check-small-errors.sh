#!/usr/bin/env bash
# Shows that the comparisons of attitudes with rates, of measurements and their corrections, of simulated measurements, of orbit determination, of first orbits, of collisions, of mean elements and of two-line elements for states notice small errors: makes one at a time in the Rust code, runs
# the test, restores the file. Exit 0 only if every error is caught. tools/check-small-errors.sh Measurement tries only those for that
# test. Takes some minutes; needs a clean src/ and a built bridge (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=quick
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'git checkout -q -- src; SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1' EXIT
missed=0 only=${1:-}
compare() { # test, cases; true if something differs
  # orbit determination takes long: with all forces only if two-body motion shows nothing
  if [[ $1 == Estimation ]]; then result=$(tools/java.sh EstimationParity $2 1 2>&1 | tail -1); [[ $result == *"VALUES DIFFER" ]] && return; fi
  result=$(tools/java.sh ${1}Parity $2 2>&1 | tail -1)
  [[ $result == *"VALUES DIFFER" ]]
}
try() { # test, file, text to replace (must occur once), new text
  local test=$1 cases=200; shift
  [[ $test == Estimation ]] && cases=5
  # some errors show only for many measurements, a bias of the second angle alone, or outliers
  [[ $test == Estimation && $3 =~ large|bias|is_outlier ]] && cases=8
  # a thrust that would become negative
  [[ $test == Estimation && $2 =~ least ]] && cases=12
  [[ $test == InitialOrbit ]] && cases=3000
  [[ $test == MeanEstimation ]] && cases=30
  # these show only in one of some hundred filters
  [[ $test == MeanEstimation && $3 =~ state,\ true|\ s\.mu\)$|filter\.point ]] && cases=200
  [[ $test == Correction ]] && cases=100
  [[ $test == Crd ]] && cases=1000
  [[ -z $only || $only == "$test" ]] || return
  OLD=$2 NEW=$3 uv run python - "$1" <<'PY' || { echo "CANNOT APPLY $1: $2"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1; then echo "NO BUILD $1: $3"; missed=1
  elif compare $test $cases; then echo "CAUGHT $test, $result | $1: $3"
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
try Measurement $m "one((observer.clock.offset(date) - satellite.clock.offset(emission) + date.since(emission)) * C)" "one((date.since(emission) + observer.clock.offset(date) - satellite.clock.offset(emission)) * C)"
try Measurement $m "let p = self.ellipsoid.geodetic(origin);" "let p = self.ellipsoid.geodetic(-self.base.offset);"
try Measurement $m "(q - p).normalize().dot(w - v)) / 2.0)" "(receiver - p).normalize().dot(w - v)) / 2.0)"
try Measurement $m "((down + up) + (out + start))" "(down + up + out + start)"
try Measurement $m "let there = satellite.after(dt - up - out)?;" "let there = back.after(-up - out)?;"
try Measurement $m "one((transit.since(start) + date.since(transit) + " "one((up + down + "
try Measurement $m "emitter.at(earth, transit.shifted(-up))" "emitter.at(earth, transit)"
try Measurement $m "one(later([observer, &second], date, sent, sent.shifted(time)))" "one(date.since(sent) + observer.clock.offset(date) - time - second.clock.offset(sent.shifted(time)))"
try Measurement $m "one(change * (-frequency / C))" "one(-change * frequency / C)"
try Measurement $m "Some([wrap(sight.alpha(), near), sight.delta()])" "Some([wrap(sight.alpha(), 0.0), sight.delta()])"
try Measurement $m "let sight = axes.apply(signal.sight(date.shifted(-signal.first()?))?.normalize());" "let sight = axes.apply(signal.sight(date.shifted(-signal.first()?))?);"
m=src/measurements/partials.rs
try Measurement $m "let q = turned(quaternion(spin.rotation), rate.0, shift);" "let q = quaternion(spin.rotation);"
try Measurement $m "let a = r / (-(r * v.norm_sq() / mu) + number(2.0));" "let a = (-(r * v.norm_sq() / mu) + number(2.0)).inverse() * r;"
try Measurement $m "let there = orbit.at(date.later(-signal.from(emission, true)?))?;" "let there = orbit.shifted(-signal.from(emission, true)?)?;"
try Measurement src/measurements.rs "self.position.scale(self.mu / (r * r * r))" "self.position.scale(self.mu / r / r / r)"
try Measurement src/measurements.rs "(tolerance, a) = (mu * 1e-9," "(tolerance, a) = (mu * 1e-6,"
try Measurement $m "a: other + p.scale(-mu / (r2.sqrt() * r2))" "a: other + q.scale(-mu / (r2.sqrt() * r2))"
try Measurement $m "let there = orbit.straight(dt - up - out);" "let there = back.straight(-up - out);"
try Measurement $m "guess.since(date), false, |shift| receiver(guess.later(-shift))" "guess.since(date.fixed()), false, |shift| receiver(guess.later(-shift))"
try Measurement $m "emitter.clock.offset(transit.later(-up).fixed())) * C" "emitter.clock.offset(transit.fixed())) * C"
try Measurement src/measurements/links.rs "((up + down) / 2.0 * C, Traced" "(up * C / 2.0 + down * C / 2.0, Traced"
try Measurement src/measurements/links.rs "Orbit::of(satellites[1], 6)" "Orbit::of(satellites[1], 0)"
try Measurement src/measurements.rs "0.5 * dt * dt], [self.position, self.velocity, a]), V" "0.5 * dt * dt], [self.position, self.velocity, self.acceleration]), V"
m=src/measurements/oneway.rs
try Measurement $m "time * (C / wavelength)" "time * C * (1.0 / wavelength)"
try Measurement $m "Orbit::fixed(&there).straight(d.shift)" "Orbit::fixed(&there)"
try Measurement $m "normalize_angle(angle, previous)" "normalize_angle(angle, 0.0)"
try Measurement $m "across(i) - sight.cross(j)" "across(i) + sight.cross(j)"
try Measurement $m "across(k) + sight.cross(l)" "k + sight.cross(l)"
try Measurement src/measurements/links.rs "|d| remote.position(d), |d|" "|d| Some(remote.at(d)?.p), |d|"
try Measurement src/measurements/partials.rs "Signal { receiver: station.in_own_frame(date), ..signal }.from" "signal.from"
m=src/measurements.rs
try Measurement $m "T { (c * t + b) * t + a }" "T { c * t * t + (b * t + a) }"
try Measurement $m "first.clock.offset(here)) - (there.since(sent)" "first.clock.offset(sent)) - (there.since(sent)"
m=src/measurements/partials.rs
try Measurement $m "date, swapped, [9, 3])?" "date, chosen, [9, 3])?"
try Measurement $m "row.d[9..21].rotate_left(6);" "row.d[9..21].rotate_left(0);"
try Measurement $m "unknowns.number(15, ambiguity)" "number(ambiguity)"
try Measurement $m "Triple(unknowns.three(i + 3, [x, y, z]))" "Triple(unknowns.three(i + 3, [y, x, z]))"
m=src/measurements/correction/atmosphere.rs
try Correction $m "(Kind::Phase { .. }, Self::Ionosphere(_, f)) => C / f" "(Kind::Phase { wavelength, .. }, Self::Ionosphere(..)) => *wavelength"
try Correction $m "Kind::ArrivalTime { second: o } => [own(1.0), second(o, -1.0)]" "Kind::ArrivalTime { second: o } => [own(1.0), second(o, 1.0)]"
try Correction $m "whole + slope" "slope"
try Correction $m "if let Kind::TurnAroundRange { .. } = kind { whole" "if let Kind::ArrivalFrequency { .. } = kind { whole"
try Correction $m "if let Kind::OneWay(_) = kind { continue; }" ""
try Correction $m "const STEP: f64 = 10.0;" "const STEP: f64 = 1.0;"
try Correction $m "((x - (start + STEP)) + (x - start)) *" "((x - start) + (x - start)) *"
try Correction $m "self.observer.ellipsoid.geodetic(self.observer.origin)" "self.observer.ellipsoid.geodetic(self.observer.base.rotation.apply_inverse(self.observer.center()))"
try Correction src/measurements/correction.rs "rows[0].v = value; return Some(());" ""
try Correction src/measurements/passage.rs "given.after(self.steps[0])?.after(self.steps[1])" "given.after(self.steps[0] + self.steps[1])"
try Correction src/ionosphere/mod.rs "solve(|x| climb(&at(x)), 0.0, 1.0, 1.0e-14, 1000).map(at)" "Some(at(0.5))"
try Correction src/ionosphere/mod.rs "let axes = ToEarth::new(earth, &base).0.inverse();" "let axes = Station::new(earth, base.latitude, base.longitude, base.altitude);"
m=src/ionosphere/klobuchar.rs
try Correction $m "((turns + number(0.11)) / 0.0137).inverse()" "number(0.0137) / (turns + number(0.11))"
try Correction $m "number(50400.0)" "number(50400.1)"
try Correction $m "(number(0.53) - turns).powi(3) * 16.0" "(number(0.53) - turns).square() * (number(0.53) - turns) * 16.0"
m=src/measurements/correction/ends.rs
try Correction $m "log((sum + d) / (sum - d))" "log(sum / (sum - d))"
try Correction $m "Some(own * C)" "None"
try Correction $m "[ends.len() - 2, ends.len() - 1].map" "[0, 1].map"
try Correction $m "let End { position, velocity, .. } = ends[ends.len() - 2];" "let End { position, velocity, .. } = ends[ends.len() - 1];"
try Correction $m "ends[0].velocity.norm());" "ends[1].velocity.norm());"
try Correction $m "case.observer.clock.correct(dates[1 + two_way as usize])" "dates[1 + two_way as usize].shifted(1e-3)"
try Correction $m "(satellite.after(dt)?, motion.shifted(dt))" "(satellite.after(dt)?, motion)"
try Correction $m "if case.passage.with_derivatives && i != 0" "if case.passage.with_derivatives"
m=src/measurements/correction/angles.rs
try Correction $m "station.after(case.earth.gcrf_to_itrf(case.date, None).rotation)" "station.after(case.earth.gcrf_to_itrf(state.date, None).rotation)"
try Correction $m "itrf(observer.clock.correct(case.date))" "itrf(case.date)"
try Correction $m "quotient(direction.dot(v), slower + T::ONE) + T::ONE" "quotient(direction.dot(v), slower + slower) + T::ONE"
try Correction $m "(V::from(barycenter) - velocity).scale" "(V::from(barycenter) - velocity - velocity).scale"
m=src/measurements/correction/links.rs
try Correction $m "Some(traced.turn.since(s.date))" "None"
try Correction $m "axes(0, own, first)?, axes(1, other, second)?], [own.center, other.center]" "axes(1, other, second)?, axes(0, own, first)?], [own.center, other.center]"
try Correction src/measurements/links.rs "traced.ends[2] = rounded(satellites[0], date.date)?;" ""
try Correction src/measurements/passage.rs "Orbit::of(satellite, 0).at(Moment::still(date))" "Orbit::of(satellite, 0).at(Moment::still(satellite.date))"
m=src/estimation/batch.rs
try Estimation $m "<= limits.threshold" "<= 1e4 * limits.threshold"
try Estimation $m "map(|(p, u)| rounded(*p, u))" "map(|(p, _)| *p)"
try Estimation $m "o.date.since(estimate.when(date))" "o.date.since(date)"
try Estimation $m "let large = columns[0].len() * columns.len() > 4096;" "let large = false;"
try Estimation $m "distance(first) <= distance(last)" "distance(first) >= distance(last)"
try Estimation $m "next.sort_by_key(|n| n.0);" ""
m=src/estimation.rs
try Estimation $m "let speed = mu * position / (v.norm() * p.norm_sq());" "let speed = mu * position / v.norm() / p.norm_sq();"
try Estimation $m "(column[r] + first * rate[r] + second * rate[r])" "(column[r] + (first + second) * rate[r])"
try Estimation $m "o.bias[..o.quantity.width()].iter().flatten().nth(j) == Some(&other)" "o.bias[j] == Some(other)"
try Estimation $m "const COEFFICIENT: f64 = 0.125;" "const COEFFICIENT: f64 = 0.1;"
m=src/estimation/filter.rs
try Estimation $m "*x = *x * b.scale / a.scale;" "*x *= b.scale / a.scale;"
try Estimation $m "(o.value[j] - predicted[j]) / o.sigma[j]" "(o.value[j] - predicted[j]) * (1.0 / o.sigma[j])"
try Estimation $m "&rest, dot_by_four)" "&rest, dot)"
try Estimation $m "model.steps(&self.state)" "model.steps(&[7e6, 0.0, 0.0, 0.0, 7e3, 0.0, 0.0])"
try Estimation src/propagation/ode.rs "1.0 - twice, theta * (2.0" "1.0 - theta, theta * (2.0"
try Estimation $m "let left_out = o.is_outlier(&predicted, self.count + 1, None)" "let left_out = o.is_outlier(&predicted, self.count, None)"
try Estimation src/estimation/unscented.rs "o.is_outlier(&last, self.count + 1, None)" "o.is_outlier(&predicted, self.count + 1, None)"
try Estimation src/estimation/unscented.rs "(1.0 - alpha * alpha + beta)" "(1.0 - alpha * alpha)"
try Estimation src/estimation/unscented.rs "s / l[j][j]" "s * (1.0 / l[j][j])"
try Estimation src/estimation/unscented.rs "for point in &mut *others { point[i] -= *x; }" ""
try Estimation src/estimation/unscented.rs "model.steps(&state)" "model.steps(&self.state)"
try Estimation src/estimation/smoother.rs "if let (true, Some(b)) = (left_out, &mut before) { b.point.clone_from(&self.point); }" ""
try Estimation src/estimation/smoother.rs "(true, Some(b))" "(false, Some(b))"
try Estimation src/estimation/filter.rs "if left_out { dot } else { dot_by_four }" "dot_by_four"
try Estimation src/estimation/unscented.rs "            state[6] = mass;" ""
try Estimation src/estimation.rs "const THRUST: f64 = 0.03125;" "const THRUST: f64 = 0.03;"
try Estimation src/propagation/maneuvers.rs "nominal: thrust, ..self }" "nominal: thrust, flow: self.flow * thrust / self.nominal, ..self }"
m=src/measurements/correction/atmosphere.rs
try Estimation $m "{ two_way: true } => Some(2.0)" "{ two_way: true } => Some(1.0)"
try Estimation $m "const LATER: f64 = 10.0;" "const LATER: f64 = 9.0;"
try Estimation $m "let orbit = Orbit::of(&satellite, 0);" "let orbit = Orbit::of(case.satellite, 0);"
try Estimation src/measurements/correction.rs "values[1] += refraction.at(values[1])" "values[1] -= refraction.at(values[1])"
m=src/estimation.rs
try Estimation $m "clock: self.clock.changed(0, &now)" "clock: self.clock"
try Estimation $m "sender.clock.changed(3, &now)" "sender.clock"
try Estimation $m "21 => d[12]" "20 => d[12]"
try Estimation $m "if value < self.least { self.least } else { value }" "value"
m=src/measurements.rs
try Estimation $m "{ emitter: emitter.changed(9, now) },
        Kind::BistaticRangeRate" "{ emitter },
        Kind::BistaticRangeRate"
try Estimation $m "if offset == self.offset { other } else { other.with_offset(offset) }" "other"
try Estimation $m "Kind::Phase { wavelength, ambiguity: now(15, ambiguity) }" "kind"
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
m=src/measurements/generation.rs
try Generation $m "period * if n - down < 0.5 { down } else { down + 1.0 } - t" "period * n.round_ties_even() - t"
try Generation $m "if sign * start.since(last) <= step =>" "if sign * start.since(last) < 0.5 * step =>"
try Generation $m "let way = if end.since(start) > 0.0 { 1 } else { -1 };" "let way = if end.since(start) >= 0.0 { 1 } else { -1 };"
try Generation $m "after(start, f) <= period.abs()" "after(start, f) <= 2.0 * period.abs()"
try Generation $m "next.shifted(-step * self.index as f64)" "next.shifted(-step * (self.index - from) as f64)"
try Generation $m "next.shifted(period - (size - 1) as f64 * step)" "next.shifted(period)"
try Generation $m "self.changes.iter().rev().find" "self.changes.iter().find"
try Generation $m "(own[i].1 == forward)" "own[i].1"
try Generation $m "steps.push((previous, end));" "if end != previous { steps.push((previous, end)); }"
try Generation $m "let date = start.shifted(wanted[i].since(*start));" "let date = wanted[i];"
try Generation $m "*near = first[0]" "*near = 0.0"
try Generation $m "position(|i| i == all).unwrap_or(0)" "position(|i| i == all)?"
try Generation $m "clock: at(i).clock, .." ".."
try Generation $m "vec![a.after(turn.since(a.date))?, b.after(turn.since(b.date))?]" "vec![a, b]"
try Generation src/propagation/mod.rs "chain(o.events.iter().map(|e| e.t))" "chain([])"
m=src/estimation/mean.rs
try MeanEstimation $m "last.since(first).next_up()" "last.since(first)"
try MeanEstimation $m "-1.5 * o.date" "-1.5000001 * o.date"
try MeanEstimation $m "powi(self.last.1, 5)" "powi(nominal.elements[0], 5)"
try MeanEstimation $m "observations[i].date < end" "observations[i].date <= end"
try MeanEstimation $m "for (x, correction) in found.iter_mut().zip(&filter.point) { *x += correction; }" "found = std::array::from_fn(|i| nominal[i] + filter.point[i]);"
try MeanEstimation $m "nominal[i] + scales[i] * ((found[i] - nominal[i]) / scales[i])" "found[i]"
try MeanEstimation $m "orbit.jacobian(Anomaly::True, mu" "orbit.jacobian(Anomaly::Mean, mu"
try MeanEstimation $m "self.count + 1, Some(&deviations)" "self.count, Some(&deviations)"
try MeanEstimation $m "acceleration: orbit.acceleration(mu, &nominal.rates)" "acceleration: orbit.acceleration(mu, &[0.0; 6])"
try MeanEstimation $m "nominal.elements[i] + correction[i] + nominal.terms[i]" "nominal.elements[i] + (correction[i] + nominal.terms[i])"
m=src/estimation/noise.rs
try MeanEstimation $m "d * d" "d * d * (1.0 + f64::EPSILON)"
try Estimation $m "row[i] = variance(i)" "row[i] = variance(0)"
try MeanEstimation src/dsst.rs "averaged.again(start, &self.state, false)" "averaged.again(start, &self.state, true)"
try MeanEstimation src/measurements.rs "elements: Some([orbit, again])" "elements: Some([orbit, orbit])"
try MeanEstimation src/measurements/correction/ends.rs "s.elements.map_or_else(|| r / (2.0 - r * s.velocity.norm_sq() / s.mu), |[orbit, _]| orbit.a)" "r / (2.0 - r * s.velocity.norm_sq() / s.mu)"
try MeanEstimation src/orbits/equinoctial.rs "other[5].abs() <= 1e-15" "other[5].abs() <= 1e-3"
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
exit $missed
