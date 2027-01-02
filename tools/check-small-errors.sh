#!/usr/bin/env bash
# Shows that the comparisons of the one interface of all propagators, of sizes of impulses, of changes of frame and frames of the Earth with derivatives, of two-line elements with derivatives, of derivatives by the dates of burns, of Earth frames, of frames of the planets, of two bodies and of stations, of the three-body problem, of motion without a central body also with manoeuvres, of tides of other conventions and bodies, of tiles on the ground, of fields of view and caps, of Walker constellations, of geometry on ellipsoids, of attitudes with rates, of measurements and their corrections, of simulated measurements, of orbit determination, also of several satellites, of first orbits, of less common forces, of the names and values of all parameters of forces, of air density with derivatives, of clock models, of clocks and ambiguities as parameters, of collisions, of covariances along orbit models, of matrices of orbit models, of those with changed states and their matrices, with impulses and other changes at events, and with small effects, of mean elements, of interpolation, of stored orbits, of almanacs, also in any frames and with derivatives, of poles by any formula, of models fitted to orbits, of two-line elements for states, of what is made of GNSS observations, of how navigation satellites turn, of messages, also those written piece by piece, of files that are written or in ORBEX format, of models of the Earth's environment, of relative motion, of optimal control, of ways, trends and frames that turn, of gravity files, of delays with derivatives, of how long signals travel, of numbers and dates with derivatives, of coordinates and orbits with derivatives, of how plates and earthquakes move stations, of propagation in other frames, of trees of frames, of frames that messages and ephemeris files name, of their rarer time systems, of all forces with derivatives, of attitude laws with derivatives, of attitude laws in propagations with forces, of attitudes in any frame, of orbits, integrators and propagators from settings and numbers, of intervals between checks, and of the older parts of the library (mathematics, time, frames, two-line elements, atmosphere, ionosphere, troposphere, tides, magnetic field, orbits, propagation, events, GNSS files, ephemerides and CCSDS messages), of files that are damaged, of tables, and of names and places of files with data and of sets of them, notice small errors: makes one at a time in the Rust code, runs
# the test, restores the file. Exit 0 only if every error is caught. tools/check-small-errors.sh Measurement tries only those for that
# test, and with a second argument only those with that in the replaced text or that exact file name. Takes some minutes; needs a clean src/ and a built bridge (tools/build.sh).
set -uo pipefail
cd "$(dirname "$0")/.."
export OREKIT_RS_PROFILE=quick
[ -z "$(git status --porcelain src)" ] || { echo "src/ has uncommitted changes"; exit 1; }
trap 'rm -f "$output"; git checkout -q -- src; SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1' EXIT
missed=0 checked= whole= times= only=${1:-} part=${2:-}
# an error may also make a comparison run for ever, or take all memory that it may have: java.sh ends it with 137 then; where Rust panics, it ends with 134, and
# with something else after an exception
output=$(mktemp)
run() {
  JAVA_OPTS="${JAVA_OPTS:--Xmx2g} -Dspeed=false" JAVA_LIMIT=${JAVA_LIMIT:-${limit:-7200}} tools/java.sh "$@" >"$output" 2>&1 &
  local java=$!
  # the first part that differs is enough
  while sleep 0.2 && kill -0 $java 2>/dev/null; do
    if grep -q '^FAIL.' "$output"; then { kill -9 $java; wait $java; } 2>/dev/null; result="$(grep -m1 '^FAIL' "$output" | cut -c1-160), VALUES DIFFER"; return; fi
  done
  wait $java 2>/dev/null
  local status=$?
  result=$(tail -1 "$output")
  case $status in 0) ;; 137) result="DOES NOT END, FAILED" ;; 134) result="CRASHES, FAILED" ;; *) [[ $result =~ (DIFFER|FAILED)$ ]] || result="STOPS WITH AN EXCEPTION, FAILED" ;; esac
}
compare() { # test, cases and perhaps the only one of them to run; true if something differs
  # orbit determination takes long: with all forces only if two-body motion shows nothing, and many cases only if few show nothing
  if [[ $1 == Estimation ]]; then run EstimationParity $2 1; [[ $result =~ (DIFFER|FAILED)$ ]] && return; fi
  if [[ $1 == ForceEstimation ]]; then run ForceEstimationParity 12; [[ $result =~ (DIFFER|FAILED)$ ]] && return; fi
  local test=$1; shift
  if few_first $test "$*"; then run ${test}Parity $sixth; [[ $result =~ (DIFFER|FAILED)$ ]] && return; fi
  run ${test}Parity "$@"
  [[ $result =~ (DIFFER|FAILED)$ ]]
}
# a sixth of the cases shows most errors; not where it fails without an error too, or where one case is chosen
few_first() { [[ $1 != Generation && $whole != *" $1:$2 "* && $2 =~ ^([0-9]+)(\ .*)?$ ]] && ((BASH_REMATCH[1] >= 30)) && sixth=$((BASH_REMATCH[1] / 6))${BASH_REMATCH[2]}; }
try() { # test, file, text to replace (must occur once), new text
  local test=$1 cases=200 limit=; shift
  [[ $test == Estimation ]] && cases=5
  # some errors show only for many measurements, a bias of the second angle alone, or outliers
  [[ $test == Estimation && $3 =~ large|bias|is_outlier ]] && cases=8
  # a thrust or a delay that would become negative, a content above its limit, and delays that are to be found
  [[ $test == Estimation && $2 =~ least|most|numbers ]] && cases=16
  # the first of these looks for some of the shift of the Earth
  [[ $test == Estimation && $2 =~ shift|emitter ]] && cases=11
  # two stations of a turn-around range that both have a delay in the ionosphere
  [[ $test == Estimation && $2 =~ rposition ]] && cases=17
  [[ $test == InitialOrbit ]] && cases=3000
  [[ $test == Refusals ]] && cases=3000
  # a step without length during a burst, or a rhythm that ends where it starts, are rare
  [[ $test == Generation && $3 =~ \>=\ 0\.0 ]] && cases=2000
  # one case of 4000 has a last step as short as a rounding error in which a measurement is made, and some of 20000 have that among
  # several satellites, simultaneous measurements that are not in the order of their values, or one with 18 values
  [[ $test == Generation && $2 == *"short[one]"* ]] && cases="2000 463"
  [[ $test == Generation && ($2 == *"last[next]"* || $2 == *"over.clone()"*) ]] && cases="10000 6081"
  [[ $test == Generation && $2 == *"first.iter()"* ]] && cases="10000 4218"
  [[ $test == Generation && $2 == *"g.values[k.."* ]] && cases="10000 6657"
  # each in one case of 800
  [[ $test == Generation && $2 =~ is_nan|next_up|ends.push ]] && cases=400
  # one satellite of 500 meets a force at the end of a step that throws it out of its orbit
  [[ $test == ForceParameters && $2 == *may_refuse* ]] && cases=500
  # these are fixed cases
  [[ $test == Generation && $3 == *dedup* ]] && cases="400 111"
  [[ $test == Generation && $2 == *first\[0\]* ]] && cases="400 9912"
  [[ $test == Generation && $2 == *origin.x.is_nan* ]] && cases=1
  [[ $test == Generation && $2 == *increased* ]] && cases="400 622"
  [[ $test == MeanEstimation ]] && cases=30
  [[ $test == MeanPartials ]] && cases="100 bodies,zonal,J2,Moon,Sun,tesseral"
  [[ $test == MeanPartials && $1 =~ surface|push|roots ]] && cases="100 sunlight,drag"
  [[ $test == MeanPartials && $2 =~ of\(some\)|s\.rule ]] && cases="30 planets"
  [[ $test == MeanPartials && $2 == *"joined(), start"* ]] && cases="30 other attraction"
  # a resonance that becomes another one is rare
  [[ $test == MeanPartials && $2 =~ NAN ]] && cases="1000 tesseral 4x4"
  # these show only in one of some hundred filters
  [[ $test == MeanEstimation && $3 =~ \ s\.mu\)$ ]] && cases="200 zonal 6,tesseral 4x4,J2 squared,Moon"
  [[ $test == MeanEstimation && $3 =~ state\),\ true ]] && cases="300 tesseral 4x4,all 6x6"
  [[ $test == MeanEstimation && $3 =~ =\>\ nominal ]] && cases="100 zonal 6,extended: zonal 6"
  # a tiny step at the last measurement
  [[ $test == MeanEstimation && $3 =~ \*\ 0\.0\ \+|match\ true|self\.motion\)\.1 ]] && cases=100
  [[ $test == MeanEstimation && $2 == *by_position* ]] && cases=100
  [[ $test == MeanEstimation && $2 =~ others|count\.\. ]] && cases="20 extended: zonal 6 with numbers"
  [[ $test == MeanEstimation && $2 =~ elements\[2\]|ellipse\(found ]] && cases="40 extended: Harris-Priester drag"
  [[ $test == MeanBatch ]] && cases=40
  [[ $test == MeanEvents ]] && cases="60 zonal,Moon,tesseral"
  # detectors with a memory, and those whose checks depend on the period
  [[ $test == MeanEvents && $2 == *"watching.restart"* ]] && cases="600 two bodies,kind=turn while enabled"
  [[ $test == MeanEvents && $2 == *"elements[0]"* ]] && cases="300 two bodies,kind=adjustable interval"
  # a mass that becomes negative, which detectors would notice
  [[ $test == MeanEvents && $2 == *"y[6] <="* ]] && cases="600 two bodies,kind=none"
  # numbers that grow until they are infinite
  [[ $test == MeanEvents && $2 =~ whole|CONTROLLED ]] && cases="300 two bodies,zonal 4,Harris"
  [[ $test == MeanForces ]] && cases="12 trends,pieces,drifts of GRGS"
  [[ $test == MeanForces && $1 =~ push ]] && cases="12 NRLMSISE-00 drag"
  [[ $test == SeveralEstimation ]] && cases=12
  # kinds of cases that are rare, which the comparison looks for
  [[ $test == SeveralEstimation && $2 == *"own > 0"* ]] && cases="400 idle"
  [[ $test == SeveralEstimation && $2 == *"sought[0].start"* ]] && cases="400 later"
  [[ $test == SeveralEstimation && $2 =~ row\[p.column\]|pictures\[k\] ]] && cases="400 shared"
  [[ $test == SeveralEstimation && $2 == *"transposed(covariance)"* ]] && cases="400 many"
  [[ $test == SeveralEstimation && $2 == "row[first + j]"* ]] && cases="400 correlated"
  # a filter that goes on with what is not a number
  [[ $test == SeveralEstimation && $2 == *"<= threshold"* ]] && cases="100 27"
  [[ $test == SeveralEstimation && $2 == *"if self.in_blocks"* ]] && cases="400 nine"
  # dates and durations of burns that are looked for
  [[ $test == SeveralEstimation && ($1 =~ timings|driven || $2 == *"&start)"*) ]] && cases="60 dates"
  [[ $test == MeanEstimation || $test == MeanBatch ]] && [[ -n ${few:-} ]] && cases=$few
  # forces that are too weak to count
  [[ $test == MeanBatch && $2 =~ has_other|from_place ]] && cases="40 planets"
  [[ $test == ForcedShift ]] && cases=20000
  [[ $test == LeastSquaresMean ]] && cases="300 $([[ $1 =~ tle ]] && echo SGP4 || echo zonal 6,tesseral 4x4,Moon,planets,sunlight)"
  [[ $test == LeastSquaresMean && $2 =~ MU,$ ]] && cases="300 SGP4"
  # what the search for the mean orbit smooths away, seen in the derivatives alone
  [[ $test == LeastSquaresMean && $2 =~ xnode\ \*\ si ]] && cases="150 near-equatorial,deep random"
  [[ $test == LeastSquaresMean && $2 =~ get_or_insert|Auxiliary|longitude: ]] && cases="300 zonal 2,J2 squared,Harris-Priester drag,all 6x6"
  [[ $test == Correction ]] && cases=100
  # each of the many models is drawn rarely
  [[ $test == Correction && $2 =~ spans.first|ArrivalTime\ \{\ \.\.\ \}\ \||0\.11|\(PI\) ]] && cases=1000
  [[ $test == Crd || $test == Shapes ]] && cases=1000
  [[ $test == Interpolation ]] && cases=1000
  [[ $test == Calendar ]] && cases=5000
  [[ $test == MessageSettings ]] && cases=3
  [[ $test == EopPrediction ]] && cases=10
  [[ $test == FieldGnssAttitude ]] && cases=20
  [[ $test == Tessellation ]] && cases=2000
  [[ $test == EphemerisFile ]] && cases=40
  [[ $test == GnssFiles ]] && cases=20
  [[ $test == GnssFiles && $1 =~ clock ]] && cases="60 clocks"
  # types, signals and time scales of a program
  [[ $test == GnssFiles && $2 =~ own_type|Some\(own\)|own\.names|other\ ==\ t|GPS..into ]] && cases="60 own"
  [[ $test == RinexWriter && $2 =~ own_scale|b.C.\ =\>|scales\( ]] && cases=600
  # a blank time of transmission in week 0 is rare, and so are files that end after one certain line
  [[ $test == RinexWriter && $2 =~ NONE\.week|i64::MIN|if\ n\ \<\ [45] ]] && cases=1200
  [[ $test == Data ]] && cases=300
  [[ $test == Daf ]] && cases=2000
  [[ $test == Units ]] && cases=50000
  [[ $test == TimeFiles ]] && cases=40000
  [[ $test == FieldOfView ]] && cases=2000
  [[ $test == Matrices ]] && cases=400
  [[ $test == TleMatrices ]] && cases=100
  [[ $test == GnssMatrices ]] && cases=6
  [[ $test == GnssFit ]] && cases="3000 200"
  # one in some hundred fits looks at such a hyperbola at the reference date alone
  [[ $test == GnssFit && $2 == *"satellite.message.toe.date)?"* ]] && cases="1 3000"
  # a hyperbola without a solution of Kepler's equation in one case of 20000
  [[ $test == GnssFit && $2 == *"orbit_at(toe"* ]] && cases="14000 1"
  [[ $test == Covariance ]] && cases=60
  [[ $test == StateChange ]] && cases=1000
  [[ $test == Impulse ]] && cases=100
  # only an attitude of the impulse itself on an orbit made from a position and velocity shows it
  [[ $test == Impulse && $2 =~ shifted\(0.0\)|facing|"if to =="|angle\(kind\) ]] && cases=1500
  # the last digit of the position moves only a few events of these detectors
  [[ $test == Impulse && $2 =~ "self.itrf()"|"let a"|station_motion ]] && cases=1500
  [[ $test == Effects ]] && cases=300
  # the last digit of a product shows only after a large change
  [[ $test == Effects && $2 =~ "sin * cos" ]] && cases=1200
  # a satellite whose state an effect makes not a number, and one without a local frame for its attitude
  [[ $test == Effects && $2 == *"x.is_nan()"* ]] && cases=400
  [[ $test == Effects && $2 == *is_defined* ]] && cases=1400
  [[ $test == FlightMatrices ]] && cases=150
  [[ $test == RelativeMotion ]] && cases=4000
  [[ $test == Utilities ]] && cases=2000
  # NeQuick takes long, and the rest does not need it
  [[ $test == DelayPartials ]] && cases="2000 47 $([[ $1 =~ ionosphere|geodetic ]] && echo 450 || echo 9)"
  # an order of adding days that matters in few cases, and tables that end below the zenith
  [[ $test == DelayPartials && ($2 == *"more - first"* || $2 == *"table.field_zenith"*) ]] && cases="12000 47 9"
  [[ $test == Partials ]] && cases="epoch 12"
  [[ $test == Partials && $2 =~ threshold|NAN ]] && cases="two-body 4"
  [[ $test == Partials && $2 =~ burn.thrust ]] && cases="impulses 4"
  [[ $test == ForcePartials ]] && cases=100
  [[ $test == ForceEstimation ]] && cases=120
  # matrices with the mass, any beginning, and the dates of burns; then these in orbit determination
  [[ $test == BurnPartials ]] && cases=120
  # a sample just before the stop of a burn that ends when the propagation starts, by less than the accuracy of a date
  [[ $test == BurnPartials && $3 == *"{ f.date <= date &&"* ]] && cases="1300 300 596"
  # an attitude towards the Earth for a force beside the edge of a shadow
  [[ $test == BurnPartials && $2 =~ work\.turning ]] && cases="1300 300 143"
  # parameters that Orekit refuses together, where no time passes
  [[ $test == BurnPartials && $1 =~ ffi ]] && cases="110 100 102"
  # an engine without thrust, whose derivatives are no numbers, with elements instead of coordinates
  [[ $test == BurnPartials && $1 =~ /ode ]] && cases="1300 0 128"
  [[ $test == BurnEstimation ]] && cases=30
  # a measurement exactly where a burn starts or stops, and one 1 s later, so that the propagation turns round exactly there
  [[ $test == BurnEstimation && $2 =~ before\ \&\&|super::shown ]] && cases="80 0 76"
  [[ $test == BurnEstimation && $2 =~ e\.found ]] && cases="80 0 6"
  [[ $test == Event ]] && cases="200 drivers,magnetic,adjustable"
  [[ $test == Event && $1 =~ zone|sphere|boundary|outline ]] && cases="150 region,footprint"
  [[ $test == MovingFrames ]] && cases=1000
  [[ $test == CcsdsFrames ]] && cases=30
  [[ $test == EphemerisFrames ]] && cases=28
  [[ $test == MessageTimes ]] && cases=60
  [[ $test == OcmStates ]] && cases=600
  [[ $test == FreeMotion ]] && cases=400
  [[ $test == FreeManeuver ]] && cases=600
  [[ $test == FreeForce ]] && cases=120
  # a second body in front of the first one that already hides part of the Sun, seen from another frame
  [[ $test == FreeForce && $3 =~ \&to|body\.into ]] && cases="400 4 sunlight-with-other-bodies"
  # or a body that is touched only between the points of a step
  [[ $test == FreeForce && $2 =~ work\.inside|motion\.lost ]] && cases="100 0 sunlight-with-other-bodies"
  # a start exactly on a node that switches an engine
  [[ $test == FreeForce && $2 =~ self\.free\.is_some ]] && cases="60 0 engine-by-events"
  # a first trial step that ends inside the Earth, and a point of an arc at which the satellite moves straight away from the centre
  [[ $test == FreeForce && $2 =~ ddy ]] && cases="200 0"
  [[ $test == FreeForce && $2 == *has_no_axes* ]] && cases="687 0"
  [[ $test == FreeEvent ]] && cases=400
  # speeds of bodies, and attitudes in other frames than that of the motion
  [[ $test == FreeEvent && $2 =~ state_in ]] && cases="1600 0 closest-approach"
  [[ $test == FreeEvent && $2 =~ frozen ]] && cases="1600 0 field-of-view,footprint"
  [[ $test == FreePartials ]] && cases=480
  # engines in an attitude that changes with the state, the edges of shadows of other bodies, and shooting
  [[ $test == FreePartials && $2 =~ burn\.own\ \&\& ]] && cases="160 0 engines-in-the-attitude-of-the-satellite"
  [[ $test == FreePartials && $2 == *work.with_rate* ]] && cases="340 0 engines-in-the-attitude-of-the-satellite"
  # a plane to stop at beside the edge of a shadow
  [[ $test == FreePartials && $2 =~ \+\ plane ]] && cases="480 0 sunlight-with-a-cylinder"
  [[ $test == FreePartials && $2 =~ p\.y\ == ]] && cases="160 5 above-a-pole"
  # attitudes along the equator of a body
  [[ $test == FreePartials && $2 =~ if\ moving ]] && cases="480 1"
  [[ $test == FreePartials && $2 =~ seen\.within ]] && cases="400 0 behind-the-Moon"
  [[ $test == FreePartials && $1 =~ ffi ]] && cases="200 0 shooting"
  [[ $test == FreePartials && $1 =~ shooting ]] && cases="200 1 shooting"
  # a correction to a state without an attitude
  [[ $test == FreePartials && $2 =~ patches\.iter ]] && cases="300 0 shooting"
  [[ $test == OtherTides ]] && cases=100
  [[ $test == Geometry ]] && cases=6000
  [[ $test == FieldTime ]] && cases="300 numbers"
  [[ $test == FieldTime && $1 =~ src/time ]] && cases="300 dates"
  [[ $test == FieldTime && $1 =~ frames ]] && cases="300 orientation"
  [[ $test == FieldTime && $1 =~ hermite|interpolation ]] && cases="300 interpolation"
  [[ $test == FieldTime && $1 =~ clocks ]] && cases="300 clocks"
  [[ $test == Guidance ]] && cases=400
  # each in one of some hundred or thousand propagations; the third number is the kind of laws, 4 for tables with gaps and rates that are not numbers
  [[ $test == Guidance && $2 == *"[i - 1].1"* ]] && cases="1200 0 1"
  [[ $test == Guidance && $3 == *"unwrap_or(Motion"* ]] && cases="500 0 2"
  [[ $test == Guidance && $2 == *"map_or(date"* ]] && cases="2300 0 0"
  [[ $test == Guidance && $2 == *"step.k[12]"* ]] && cases=900
  [[ $test == Guidance && $2 == *"if frozen"* ]] && cases=1600
  [[ $test == Guidance && $2 == *"watchers[i]"* ]] && cases=2000
  [[ $test == Guidance && $2 == *"self.guide.is_some() }"* ]] && cases="800 2 4"
  [[ $test == Guidance && $2 == *"= f64::NAN"* ]] && cases="1400 9 4"
  [[ $test == Guidance && $2 == *"thrust == 0.0"* ]] && cases="3500 16 4"
  [[ $test == Guidance && $2 == *"self.left_range"* ]] && cases="1400 6 4"
  [[ $test == FieldOrbit ]] && cases="200 coordinates"
  [[ $test == FieldOrbit && $1 =~ orbits|field_lu|plain ]] && cases="300 orbits"
  [[ $test == FieldOrbit && $1 =~ interpolation|absolute|spans ]] && cases="300 interpolation,frames,spans"
  [[ $test == FieldEncounter ]] && cases=60
  [[ $test == FieldRelativeMotion ]] && cases=30
  [[ $test == FieldRelativeManeuver ]] && cases=100
  # the last part says itself how many
  [[ -n ${CASES+x} ]] && cases=$CASES
  [[ -z $only || $only == "$test" ]] && [[ $2 == *"$part"* || $1 == "$part" ]] || return
  # without an error the comparison must pass, or it would seem to catch all of them
  if [[ $checked != *" $test:$cases "* ]]; then
    checked+=" $test:$cases "
    SKIP_JAVA=1 tools/build.sh --lib >/dev/null 2>&1
    local since=$SECONDS
    run ${test}Parity $cases
    times+="$((SECONDS - since)) $test:$cases"$'\n'
    [[ $result == *IDENTICAL* ]] || { echo "FAILS WITHOUT AN ERROR $test, $result"; missed=1; }
    if [[ $test == ForceEstimation ]]; then run ForceEstimationParity 12; [[ $result == *IDENTICAL* ]] || { echo "FAILS WITHOUT AN ERROR $test, $result"; missed=1; }; fi
    if few_first $test "$cases"; then run ${test}Parity $sixth; [[ $result == *IDENTICAL* ]] || whole+=" $test:$cases "; fi
  fi
  # with an error it has five times as long as without one, since some comparisons take very long on a busy machine
  local seconds key
  while read -r seconds key; do [[ $key == "$test:$cases" ]] && limit=$((5 * seconds > 300 ? 5 * seconds : 300)); done <<<"$times"
  OLD=$2 NEW=$3 uv run python - "$1" <<'PY' || { echo "CANNOT APPLY $1: $2"; missed=1; return; }
import os, sys
path, old = sys.argv[1], os.environ["OLD"]
text = open(path).read()
if text.count(old) != 1: sys.exit(1)
open(path, "w").write(text.replace(old, os.environ["NEW"]))
PY
  if ! built=$(SKIP_JAVA=1 tools/build.sh --lib 2>&1); then echo "NO BUILD $1: $3"; tail -n 8 <<<"$built"; missed=1
  elif compare $test $cases; then echo "CAUGHT $test, $result | $1: $3"
  else echo "MISSED $test, $result | $1: $3"; missed=1; fi
  git checkout -q -- "$1"
}
m=src/attitude/moving.rs
try Attitude $m "let jerk = Vector3::combine([-3.0 * p.dot(v) / r2," "let jerk = Vector3::combine([-3.0 * (p.dot(v) / r2),"
try Attitude $m "let second = (linear_combination(u, w) + v[0] * v[0]" "let second = (linear_combination(u, w) - v[0] * v[0]"
try Attitude src/attitude/sequence.rs "s.past == s.future && s.duration != 0.0" "s.past == s.future"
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
try Attitude $m "if (p - from).dot(sight) < 0.0 { Err(Orekit::AttitudePointingLawDoesNotPointToGround.into()) } else { Ok(p) }" "Ok(p)"
try Attitude src/ellipsoid.rs "if (near - start).abs() < (far - start).abs() { near } else { far }" "far"
try Attitude src/ellipsoid.rs "let near = if b < 0.0 { (b - s) / a } else { c / (b + s) };" "let near = (b - s) / a;"
q=src/attitude/sequence.rs
try Attitude $q "let wanted = if event.increasing" "let wanted = if !event.increasing"
try Attitude $q "if !forward && s.past != s.future { d.measure" "if false { d.measure"
try Attitude $q "line.phase(date) != Phase::Law(if forward { s.past } else { s.future })" "line.phase(date) == Phase::Law(if forward { s.future } else { s.past })"
try Attitude $q "splice(..0, [(start, turn), (end, line.first)])" "splice(..0, [(start, turn), (end, Phase::Law(s.past))])"
try Attitude $q "find(|p| p.0 <= date)" "find(|p| p.0 < date)"
try Attitude $q "if s.duration == 0.0 { d.response = Response::Restart; } else " ""
try Attitude $q "line.later.insert(0, (date, line.first));" "line.later.push((date, line.first));"
try Attitude $q "if forward { line.later.push((date, Phase::Law(s.future))); }" "if forward { line.later.push((date, Phase::Law(s.past))); }"
try Attitude src/events/search.rs "self.restarts.push((date, orbit));" ""
try Attitude src/events/search.rs "if forward { r.0 <= date } else { date < r.0 }" "if forward { r.0 <= date } else { r.0 <= date }"
try Attitude src/events/search.rs "for l in &mut flight.live { l.restart(self.to >= at.0); }" ""
try Attitude src/lof.rs "Second::vector(v, a, keplerian_jerk(p, v, a))" "Second::vector(v, a, Vector3::ZERO)"
try Attitude src/math/scalar.rs "dd: (self.dd - if T::VARIES { d.square() * 2.0 } else { d * 2.0 * d }) / twice" "dd: self.dd / twice - d * d / v"
m=src/measurements.rs
try Measurement src/geodetic.rs "(altitude + n * (g * g))" "(altitude + n * g * g)"
try Measurement $m "count > 10 ||" "count > 1 ||"
try Measurement $m "<= 2.0 * ulp(delay)" "<= 1e6 * ulp(delay)"
try Measurement $m "one((observer.clock.offset(date)? - sent + date.since(emission)) * C)" "one((date.since(emission) + observer.clock.offset(date)? - sent) * C)"
try Measurement $m "let p = self.ellipsoid.geodetic(origin);" "let p = self.ellipsoid.geodetic(-self.base.offset);"
try Measurement $m "(q - p).normalize().dot(w - v)) / 2.0)" "(receiver - p).normalize().dot(w - v)) / 2.0)"
try Measurement $m "((down + up) + (out + start))" "(down + up + out + start)"
try Measurement $m "let there = satellite.after(dt - up - out)?;" "let there = back.after(-up - out)?;"
try Measurement $m "one((transit.since(start) + date.since(transit) + " "one((up + down + "
try Measurement $m "emitter.seen(earth, transit.shifted(-up))" "emitter.seen(earth, transit)"
try Measurement $m "one(later([observer, &second], date, sent, sent.shifted(time))?)" "one(date.since(sent) + observer.clock.offset(date)? - time - second.clock.offset(sent.shifted(time))?)"
try Measurement $m "one(change * (-frequency / C))" "one(-change * frequency / C)"
try Measurement $m "Ok([wrap(sight.alpha(), near), sight.delta()])" "Ok([wrap(sight.alpha(), 0.0), sight.delta()])"
try Measurement $m "let sight = axes.apply(signal.sight(date.shifted(-signal.first()?))?.normalize());" "let sight = axes.apply(signal.sight(date.shifted(-signal.first()?))?);"
m=src/measurements/partials.rs
try Measurement $m "rotation: turned(quaternion(spin.rotation), rate.0, date.shift)" "rotation: quaternion(spin.rotation)"
try Measurement $m "let a = r / (-(r * v.norm_sq() / mu) + 2.0);" "let a = (-(r * v.norm_sq() / mu) + 2.0).inverse() * r;"
try Measurement $m "let there = orbit.at(date.later(-signal.from(emission, true)?))?;" "let there = orbit.shifted(-signal.from(emission, true)?)?;"
try Measurement src/measurements.rs "self.position.scale(self.mu / (r * r * r))" "self.position.scale(self.mu / r / r / r)"
try Measurement src/measurements.rs "(tolerance, a) = (mu * 1e-9," "(tolerance, a) = (mu * 1e-6,"
f=src/measurements/filtering.rs
try Measurement $f "- threshold < 0.0" "- threshold <= 0.0"
try Measurement $f "earth.gcrf_to_itrf(s.date, None)" "earth.gcrf_to_itrf(s.date.shifted(1.0), None)"
try Measurement $f ".abs() > limits[i]" ".abs() >= limits[i]"
try Measurement $f "(0..2).any" "(0..1).any"
try Measurement $m "a: other + p.scale(-mu / (r2.sqrt() * r2))" "a: other + q.scale(-mu / (r2.sqrt() * r2))"
try Measurement $m "let there = orbit.straight(dt - up - out);" "let there = back.straight(-up - out);"
try Measurement $m "guess.since(date), false, |shift| receiver(guess.later(-shift))" "guess.since(date.fixed()), false, |shift| receiver(guess.later(-shift))"
try Measurement $m "let ahead = emitter.clock.offset(transit.later(-up).fixed())?;" "let ahead = emitter.clock.offset(transit.fixed())?;"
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
try Measurement $m "first.clock.offset(here)?) - (there.since(sent)" "first.clock.offset(sent)?) - (there.since(sent)"
m=src/measurements.rs
try Measurement $m "self.standing_at(self.origin + self.moved(earth, date, self.origin))" "self.standing_at(self.origin)"
try Measurement $m "&self.ellipsoid, origin, date))" "&self.ellipsoid, origin, date.shifted(1.0)))"
try Measurement $m "translation: back.apply_inverse(there.origin)" "translation: there.station.inverse().offset"
try Correction $m "on.map_or(to_gcrf, |on| to_gcrf.then(&on))" "to_gcrf"
try Measurement src/displacement/mod.rs "sum + d.at(earth, shift, shape, p, date)" "sum + d.at(earth, shift, shape, p + sum, date)"
try Measurement src/displacement/mod.rs "sum + d.at(earth, shift, shape, p, date)" "d.at(earth, shift, shape, p, date)"
m=src/measurements/partials.rs
try Measurement $m "if self.observer.moves.is_none() { return self.origin; }" "return self.origin;"
try Measurement $m "if self.observer.moves.is_none() { geodetic::position(ellipsoid, place) } else { origin }" "geodetic::position(ellipsoid, place)"
try Measurement $m "Unknowns::bits(6, swapped), Order" "Unknowns::bits(6, chosen), Order"
try Measurement $m "row.d[9..21].rotate_left(6);" "row.d[9..21].rotate_left(0);"
try Measurement $m "unknowns.number(order.ambiguity, ambiguity)" "number(ambiguity)"
try Measurement $m "Triple(unknowns.three(i + 3, [x, y, z]))" "Triple(unknowns.three(i + 3, [y, x, z]))"
m=src/measurements/correction/atmosphere.rs
try Correction $m "(Kind::Phase { .. }, Self::Ionosphere(_, f, _)) => C / f" "(Kind::Phase { wavelength, .. }, Self::Ionosphere(..)) => *wavelength"
try Correction $m "Kind::ArrivalTime { second: o } => [own(1.0), second(o, -1.0)]" "Kind::ArrivalTime { second: o } => [own(1.0), second(o, 1.0)]"
try Correction $m "whole + slope" "slope"
try Correction $m "if let Kind::TurnAroundRange { .. } = kind { whole" "if let Kind::ArrivalFrequency { .. } = kind { whole"
try Correction $m "if let Kind::OneWay(_) = kind {" "if false {"
try Correction $m "difference([x, y, z][k], 10.0," "difference([x, y, z][k], 1.0,"
try Correction $m "((x - (start + step)) + (x - start)) *" "((x - start) + (x - start)) *"
try Correction $m "ellipsoid.geodetic(if dt == 0.0 { origin } else { self.origin(satellite.date) })" "ellipsoid.geodetic(origin)"
try Correction $m "let observer = &self.observer.known_at(self.earth, date)?;" "let observer = self.observer;"
try Correction $m "if there.moves.is_none() { return back" "if true { return back"
try Correction src/measurements/correction.rs "rows[0].v = value; return Ok(());" ""
try Correction src/measurements/correction.rs "Kind::ArrivalTime { .. } | Kind::TurnAroundRange { .. }" "Kind::ArrivalTime { .. }"
try Correction $m "zenith(spans, others, there.date)?" "zenith(spans, others, satellite.date)?"
try Correction $m "zenith(spans, others, date)?" "zenith(spans, others, orbit.date.date)?"
try Correction $m "rfind(|s| s.since <= date)" "find(|s| s.since <= date)"
try Correction $m "collect(numbers, number, sign * change)" "collect(numbers, number, change)"
try Correction $m "{ one.1[0] += change; }" "{ one.1[0] = change; }"
try Correction $m "(second, rate(0.0, b))]" "(second, rate(a, b))]"
try Correction $m "[(first, (one(now.v, a) / unit).d[0])" "[(first, a)"
try Correction $m "if medium.has_unknowns() { orbit.by_attraction() } else { orbit }" "orbit"
try Correction $m "spans.iter().any(|s| s.found.is_some())" "spans.iter().all(|s| s.found.is_some())"
try Correction $m "Arrival { utc: &self.earth.utc, date, point }" "Arrival { utc: &self.earth.utc, date: date.shifted(43200.0), point }"
try Correction $m "source.needs_azimuth() { azimuth(local) }" "false { azimuth(local) }"
try Correction $m "source.needs_azimuth() { Tracking::new(local).azimuth }" "false { Tracking::new(local).azimuth }"
try Correction src/measurements/correction/links.rs "unknowns.add(3, &mut value, none(change.v));" "for k in 3..6 { unknowns.add(k, &mut value, none(change.v)); }"
try Correction $m ".or(spans.first())" ""
try Correction src/measurements/passage.rs "let there = given.after(self.steps[0])?;" "return given.after(self.steps[0] + self.steps[1]); let there = *given;"
try Correction src/ellipsoid/lines.rs "solve(|k| climb(&at(k)), 0.0, 1.0, 1e-14, 1000).map(at)" "Some(at(0.5))"
try Correction src/ionosphere/partials.rs "let back = to_earth.0.inverse();" "let back = crate::ground::Station::at(earth, &base);"
m=src/ionosphere/klobuchar.rs
try Correction $m "((turns + 0.11) / 0.0137).inverse()" "T::from(0.0137) / (turns + 0.11)"
try Correction $m "(local - 50400.0) * (pi" "(local - 50400.1) * (pi"
try Correction $m "(-turns + 0.53).powi(3) * 16.0" "(-turns + 0.53).square() * (-turns + 0.53) * 16.0"
m=src/measurements/correction/ends.rs
try Correction $m "log((sum + d) / (sum - d))" "log(sum / (sum - d))"
try Correction $m "Ok(own * C)" "None"
try Correction $m "[ends.len() - 2, ends.len() - 1].map" "[0, 1].map"
try Correction $m "let End { position, velocity, .. } = ends[ends.len() - 2];" "let End { position, velocity, .. } = ends[ends.len() - 1];"
try Correction $m "ends[0].velocity.norm());" "ends[1].velocity.norm());"
try Correction $m "case.observer.clock.correct(dates[1 + two_way as usize])" "dates[1 + two_way as usize].shifted(1e-3)"
try Correction $m "(satellite.after(dt)?, motion.shifted(dt))" "(satellite.after(dt)?, motion)"
try Correction $m "if case.passage.with_derivatives && i != 0" "if case.passage.with_derivatives"
m=src/measurements/correction/angles.rs
try Correction $m "let turned = case.earth.gcrf_to_itrf(case.date, None).rotation;" "let turned = case.earth.gcrf_to_itrf(state.date, None).rotation;"
try Correction $m "case.observer.known_at(case.earth, s.date)?.station" "case.observer.known_at(case.earth, case.date)?.station"
try Correction $m "observer.at_date(case.earth, case.date).station.after" "observer.station.after"
try Correction $m "itrf(observer.clock.correct(case.date)?)" "itrf(case.date)"
try Correction $m "quotient(direction.dot(v), slower.and_one()).and_one()" "quotient(direction.dot(v), slower + slower).and_one()"
try Correction $m "(V::from(barycenter) - velocity).times" "(V::from(barycenter) - velocity - velocity).times"
m=src/measurements/correction/links.rs
try Correction $m "Some(traced.turn.since(s.date))" "None"
try Correction $m "[at(0, first)?, at(1, second)?]" "[at(0, second)?, at(1, first)?]"
m=src/measurements/correction/ends.rs
try Correction $m "v.at(at.rotation.apply_inverse(direction))" "v.at(at.rotation.apply(direction))"
try Correction $m "receiver.variation(to, -between)?" "receiver.variation(to, between)?"
try Correction $m "receiver.variation(to, -between)?" "receiver.variation(to, -way(Vector3::ZERO, Vector3::ZERO))?"
try Correction $m " + sender.variation(from, between)? + receiver" " + receiver"
try Correction src/ffi/measurements.rs "[of(0), of(1)]" "[of(1), of(0)]"
try Correction src/measurements/links.rs "traced.ends[2] = rounded(satellites[0], date.date)?;" ""
try Correction src/measurements/passage.rs "Orbit::of(satellite, 0).at(Moment::still(date))" "Orbit::of(satellite, 0).at(Moment::still(satellite.date))"
m=src/estimation/batch.rs
try Estimation $m "<= most" "<= 1e4 * most"
try Estimation $m "map(|(p, u)| rounded(*p, u))" "map(|(p, _)| *p)"
try Estimation $m "when: estimates[0].0.when(at[0].1.date)" "when: at[0].1.date"
try Estimation $m "let large = columns[0].len() * columns.len() > 4096;" "let large = false;"
try Estimation $m "distance(earliest) <= distance(latest)" "distance(earliest) >= distance(latest)"
try Estimation $m "next.sort_by_key(|n| n.0);" ""
m=src/estimation.rs
try Estimation $m "let speed = mu * position / (v.norm() * p.norm_sq());" "let speed = mu * position / v.norm() / p.norm_sq();"
try Estimation $m "(column[r] + first * rate[r] + second * rate[r])" "(column[r] + (first + second) * rate[r])"
try Estimation $m "o.bias[..o.quantity.width()].iter().flatten().nth(j) == Some(&other)" "o.bias[j] == Some(other)"
try Estimation src/forces/partials/mod.rs "const COEFFICIENT: f64 = 0.125;" "const COEFFICIENT: f64 = 0.1;"
m=src/estimation/filter.rs
try Estimation $m "*x = *x * b.scale / a.scale;" "*x *= b.scale / a.scale;"
try Estimation $m "(o - p) / s)" "(o - p) * (1.0 / s))"
try Estimation $m "&rest, dot_in_blocks)" "&rest, dot)"
try Estimation $m "model.steps(&self.states[k], changed.forces().mu)" "model.steps(&[7e6, 0.0, 0.0, 0.0, 7e3, 0.0, 0.0], changed.forces().mu)"
try Estimation src/propagation/ode.rs "1.0 - twice, theta * (2.0" "1.0 - theta, theta * (2.0"
try Estimation $m "if self.is_outlier(predicted, count, None)" "if self.is_outlier(predicted, count - 1, None)"
try Estimation src/estimation/unscented.rs "numbers.is_outlier(&last, self.count + 1, None)" "numbers.is_outlier(&predicted, self.count + 1, None)"
try Estimation src/estimation/unscented.rs "(1.0 - alpha * alpha + beta)" "(1.0 - alpha * alpha)"
try Estimation src/estimation/unscented.rs "s / l[j][j]" "s * (1.0 / l[j][j])"
try Estimation src/estimation/unscented.rs "for point in &mut *others { point[i] -= *x; }" ""
try Estimation src/estimation/unscented.rs "model.steps(&state, self.places" "model.steps(&self.states[k], self.places"
try Estimation src/estimation/smoother.rs "if let (true, Some(b)) = (left_out, &mut before) { b.point.clone_from(&self.point); }" ""
try Estimation src/estimation/smoother.rs "(true, Some(b))" "(false, Some(b))"
try Estimation src/estimation/filter.rs "self.in_blocks = !left_out;" "self.in_blocks = true;"
try Estimation src/estimation/unscented.rs "                state[6] = ends[k][6];" ""
try Estimation src/forces/partials/mod.rs "const THRUST: f64 = 0.03125;" "const THRUST: f64 = 0.03;"
try Estimation src/propagation/maneuvers.rs "nominal: thrust, ..self }" "nominal: thrust, flow: self.flow * thrust / self.nominal, ..self }"
m=src/measurements/correction/atmosphere.rs
try Estimation $m "{ two_way: true } => Some(2.0)" "{ two_way: true } => Some(1.0)"
try Estimation $m "const LATER: f64 = 10.0;" "const LATER: f64 = 9.0;"
try Estimation $m "let orbit = Orbit::of(&satellite, 0).by_position();" "let orbit = Orbit::of(case.satellite, 0);"
try Estimation src/measurements/correction.rs "values[1] += refraction.at(values[1])" "values[1] -= refraction.at(values[1])"
m=src/estimation.rs
try Estimation $m "clock: self.clock.changed(0, now)" "clock: self.clock"
try Estimation $m "sender.clock.changed(3, now)" "sender.clock"
try Estimation src/measurements/correction/links.rs "i == first + AMBIGUITY {" "i == first + AMBIGUITY - 1 {"
try Estimation $m "if value < least { least } else" ""
try Estimation $m "if value > most { most } else" ""
try Estimation $m "self.numbers.iter().find(|n| n.0 == other)" "self.numbers.first()"
m=src/measurements.rs
try Estimation $m "{ emitter: emitter.changed(9, 22, now) },
        Kind::BistaticRangeRate" "{ emitter },
        Kind::BistaticRangeRate"
try Estimation $m "if offset == self.offset { other } else { other.with_offset(offset) }" "other"
try Estimation $m "Kind::Phase { wavelength, ambiguity: now.of(AMBIGUITY, ambiguity) }" "kind"
m=src/troposphere/delays.rs
try Estimation src/troposphere/weather.rs "(-(dh * 2.26e-5) + 1.0).pow(5.225)" "(-(dh * 2.26e-5) + 1.0).pow(5.255)"
try Estimation $m "((sine + 0.01) * lift(a)" "((sine + 0.02) * lift(a)"
try Estimation src/troposphere/mapping.rs "(a / (b / (c + sine) + sine) + sine)" "(a / (b / (b + sine) + sine) + sine)"
try Estimation src/estimation.rs "|e| e * sigma)" "|e| *e)"
m=src/math/levenberg_marquardt.rs
try Estimation $m "const FIRST_STEP: f64 = 100.0;" "const FIRST_STEP: f64 = 10.0;"
try Estimation $m "0.1 * radius || low == 0.0" "0.05 * radius || low == 0.0"
try Estimation $m "if !accepted && rule.one_matrix { current.columns = next.columns; }" ""
try Estimation $m "work[pj] *= scale[pj] / length;" "work[pj] /= length;"
m=src/estimation/initial.rs
try InitialOrbit $m "let b = d.cross(r2);" "let b = r2.cross(d).scale(-1.0000000000000002);"
try InitialOrbit $m "mu / 12.0 / (n * n * n)" "mu / (12.0 * n * n * n)"
try InitialOrbit $m "- 4.0 * d1 * d1 / d_sq - r * r" "- 4.0 * d1 * d1 / d_sq - position.norm_sq()"
try InitialOrbit $m "[o1, o3, o3])?" "[o1, self.observers[1], o3])?"
try InitialOrbit $m "a.swap(max, col);" "let _ = &mut a;"
try InitialOrbit $m "miss.abs() > 1e-14" "miss.abs() > 1e-13"
try InitialOrbit $m "unit(sights[1].cross(c).cross(sights[1]))?;" "sights[1].cross(c).cross(sights[1]);"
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
try Collision $m "[m[self.axes[0]], m[self.axes[1]]]" "[m[self.axes[1]], m[self.axes[0]]]"
try Collision $m "c[2][2] - dot(slope, cross)" "c[2][2] + dot(slope, cross)"
try Collision $m "(1.0 + steep).sqrt() + steep.sqrt()" "(1.0 + steep).sqrt() - steep.sqrt()"
try Collision $m "let slope = [dot(cross, column([1.0, 0.0])?), dot(cross, column([0.0, 1.0])?)];" "let slope = [dot(cross, second?), dot(cross, first?)];"
try Collision $m "plane[0][0].abs() < SINGULAR || plane[1][1].abs() < SINGULAR" "true"
try Collision $m "f64 { self.relative.position.norm() }" "f64 { if self.view.is_none_or(|v| v.covariance[0][0].is_nan()) { f64::NAN } else { self.relative.position.norm() } }"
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
try MeanElements src/dsst/osculating.rs "if dates.last() == Some(date)" "if false"
try MeanElements $m "u.a + whole * (n + 1) as f64" "u.a + whole * ((n + 1) as f64 * (1.0 + f64::EPSILON))"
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
try MeanElements $m "cos[3] - (c0 + c2)" "cos[3] - (c0 - c2)"
try MeanElements $m "x.e * by_b + if x.e" "x.e * own + if x.e"
m=src/dsst/surface.rs
try MeanElements $m "= rule.unwrap_or(RULES[RULES.len() - 1])" "= RULES[RULES.len() - 1]"
try MeanElements $m "u2 = u2 + (u[j + l] * rho(l)" "v2 = v2 + (u[j + l] * rho(l)"
m=src/dsst/osculating.rs
try MeanElements $m "sum[i] + c[i] * cos + s[i] * sin;" "sum[i] + (c[i] * cos + s[i] * sin);"
try MeanElements $m "kind: Anomaly::True });" "kind: Anomaly::Eccentric });"
m=src/dsst/surface.rs
try MeanElements $m "{ 6.0e-10 }" "{ 6.0e-12 }"
try MeanElements $m "- lost[j];" ";"
try MeanElements $m ".abs() >= 1.0e-6" ".abs() >= 1.0e-3"
m=src/dsst/hansen.rs
try MeanElements $m "const SLICE: i32 = 10;" "const SLICE: i32 = 11;"
m=src/dsst/coefficients.rs
try MeanElements $m "&list(&[&[0.0, -d], &[-d]])" "&list(&[&[0.0, -d], &[d]])"
try MeanElements src/math/polynomial.rs "slope * x + value" "x * (slope + value / x)"
try MeanElements src/dsst.rs "(x.q.square() + x.p.square()).sqrt().atan()" "((x.q * x.q + x.p * x.p).sqrt() * (1.0 + f64::EPSILON)).atan()"
m=src/tle/generation.rs
try Tle $m "tolerance: 1.0e-10" "tolerance: 1.0e-9"
try Tle $m "-w.y / (1.0 + w.z)" "-w.y * (1.0 / (1.0 + w.z))"
try Tle $m "Anomaly::True)" "Anomaly::Mean)"
try Tle $m "size < 1.0e-9 { -9 }" "size < 1.0e-6 { -6 }"
try Tle $m "(normalize_angle(anomaly, PI) + epoch" "(anomaly + epoch"
m=src/measurements/generation.rs
try Generation src/measurements/generation.rs "to.abs().next_up() - to.abs()" "-1.0"
try Generation src/measurements/generation.rs "if short[one] { over[one] = ends.len() - 1; }" ""
try Generation src/measurements/generation.rs "over.clone()" "vec![usize::MAX; over.len()]"
try Generation src/measurements/generation.rs "last[next] = steps.len();" "last[next] = steps.len() + 1;"
try Generation src/measurements/generation.rs "first.iter().zip(second)" "a.values.iter().zip(&b.values)"
try Generation src/ffi/generation.rs "&g.values[k..]" "&g.values[..]"
try Generation src/propagation/mod.rs "ends.push(o.t);" "ends.push(o.t); ends.sort_by(|a, b| if forward { a.total_cmp(b) } else { b.total_cmp(a) });"
try Generation src/events/watching.rs "        self.increased.push(increasing);
        let (date, increasing) = self.live[k].told(self.start.shifted(t), increasing);" "        let (date, increasing) = self.live[k].told(self.start.shifted(t), increasing);
        self.increased.push(increasing);"
try Generation $m "period * if n - down < 0.5 { down } else { down + 1.0 } - t" "period * n.round_ties_even() - t"
try Generation $m "if sign * start.since(last) <= step =>" "if sign * start.since(last) < 0.5 * step =>"
try Generation $m "let way = if end.since(start) > 0.0 { 1 } else { -1 };" "let way = if end.since(start) >= 0.0 { 1 } else { -1 };"
try Generation $m "after(start, f) <= period.abs()" "after(start, f) <= 2.0 * period.abs()"
try Generation $m "next.shifted(-step * self.index as f64)" "next.shifted(-step * (self.index - from) as f64)"
try Generation $m "next.shifted(period - (size - 1) as f64 * step)" "next.shifted(period)"
try Generation $m "self.changes.iter().rev().find" "self.changes.iter().find"
try Generation $m "(own[i].1 == forward)" "own[i].1"
try Generation src/measurements/generation.rs "else { (previous, end) }" "else { (start, end) }"
try Generation src/ffi/generation.rs "p.item.observer(earth, moves)" "p.item.observer(earth, &[])"
try Estimation src/ffi/estimation.rs "m.observer(ellipsoid, &all.moves)" "m.observer(ellipsoid, &[])"
try Generation $m "satellite(wanted[i].since(*start), y, &slope())" "Satellite { date: wanted[i], ..satellite(wanted[i].since(*start), y, &slope()) }"
# an event at the exact end of a step is followed by a step without length
try Generation src/propagation/mod.rs "        ends.push(o.t);" "        ends.push(o.t); ends.dedup();"
try Generation $m "*near = first[0]" "*near = 0.0"
try Generation src/measurements.rs " there.origin.x.is_nan())" "true"
try Generation src/measurements.rs "measured.shifted(received.since(measured))" "received"
try Generation $m "position(|i| i == all).unwrap_or(0)" "position(|i| i == all)?"
try Generation $m "clock: at(i).clock, .." ".."
try Generation $m "vec![a.after(turn.since(a.date))?, b.after(turn.since(b.date))?]" "vec![a, b]"
try Generation src/propagation/mod.rs "chain(o.events.iter().map(|e| e.t))" "chain([])"
m=src/estimation/mean.rs
try MeanEstimation $m "last.since(first).next_up()" "last.since(first)"
try MeanEstimation $m "-1.5 * o.date" "-1.5000001 * o.date"
try MeanEstimation $m "powi(self.last.1, 5)" "powi(nominal.elements[0], 5)"
try MeanEstimation $m "observations[i].date < end" "observations[i].date < end.shifted(-60.0)"
try MeanEstimation $m "Way::Unscented(_) => *x + self.point[i]" "Way::Unscented(_) => nominal[i] + self.point[i]"
try MeanEstimation $m "nominal[i] + scales[i] * ((found[i] - nominal[i]) / scales[i])" "nominal[i]"
try MeanEstimation $m "orbit.jacobian(Anomaly::True, mu" "orbit.jacobian(Anomaly::Mean, mu"
try MeanEstimation $m "self.count + 1, Some(&deviations)" "self.count, Some(&deviations)"
try MeanEstimation $m "acceleration: orbit.acceleration(mu, &nominal.rates)" "acceleration: orbit.acceleration(mu, &[0.0; 6])"
try MeanEstimation $m "nominal.elements[i] + correction[i] + nominal.terms[i])" "nominal.elements[i] + (correction[i] + nominal.terms[i]))"
m=src/estimation/noise.rs
try MeanEstimation $m "let d = deviations[i].value(dt); d * d };" "let d = deviations[i].value(dt); d * d * (1.0 + f64::EPSILON) };"
try Estimation $m "row[i] = variance(i)" "row[i] = variance(0)"
try MeanEstimation src/dsst.rs "averaged.again(start, &first(&self.state), false)" "averaged.again(start, &first(&self.state), true)"
try MeanEstimation src/measurements.rs "again: Some(again)" "again: Some(orbit)"
try MeanEstimation src/measurements/correction/ends.rs "s.elements.map_or_else(|| r / (2.0 - r * s.velocity.norm_sq() / s.mu), |e| e.orbit.a)" "r / (2.0 - r * s.velocity.norm_sq() / s.mu)"
try MeanEstimation src/orbits/equinoctial.rs "other[5] -= mean_motion(self.a, mu);" "other[5] -= mean_motion(self.a, mu) * 1.000001;"
m=src/estimation/mean.rs
try MeanEstimation $m "multiply(&change.transition.elements, back)" "multiply(back, &change.transition.elements)"
try MeanEstimation $m "*x = *x * b / a;" "*x = *x * (b / a);"
try MeanEstimation $m "+ correction[i] + nominal.terms[i] + dot(&change.terms.elements[i], &correction)" "+ correction[i] + (nominal.terms[i] + dot(&change.terms.elements[i], &correction))"
try MeanEstimation $m "+ change.terms.elements[i][j]" "+ change.terms.elements[j][i]"
try MeanEstimation $m "fold(orbit, |o, &dt| o.shifted(mu, dt))" "fold(orbit, |o, _| o)"
e=src/measurements/ellipse.rs
try MeanEstimation $e "let a = r / (-energy).plus(2.0);" "let a = (-energy).plus(2.0).inverse() * r;"
try MeanEstimation $e "(x - d * z * wx) / r" "(x - d * (z * wx)) / r"
try MeanEstimation $e "a * (f * c + g * s) / r" "a * ((f * c + g * s) / r)"
try MeanEstimation $e "+ self.mean_motion() * dt" "+ self.mean_motion() * dt.v"
try MeanEstimation $e "(one - (ex2 + ey2)).sqrt()" "(one - ex2 - ey2).sqrt()"
try MeanEstimation $e "factor * (c - beta * ex * e_cos)" "factor * (c - beta * (ex * e_cos))"
try MeanEstimation src/measurements/partials.rs "elements: Some(self.moved(e, first)?)" "elements: Some(e)"
try MeanEstimation $m "+ elements[2] * elements[2] >= 1.0" "+ elements[2] * elements[2] >= 1e9"
try MeanEstimation src/measurements/correction/atmosphere.rs "Orbit::of(&satellite, 0).by_position()" "Orbit::of(&satellite, 0)"
try MeanEstimation $m "*x = *x / sigma * scale;" "*x = *x * scale / sigma;"
try MeanEstimation $m "/ scales[i] + self.point[i])" "* 0.0 + self.point[i])"
try MeanEstimation $m "terms: match date < end {" "terms: match true {"
try MeanEstimation $m "row.extend((0..others.len()).map(|i| estimate.by_number(o, j, i)));" "row.extend(others.iter().map(|_| 0.0));"
try MeanEstimation $m "self.update(&observations[i], &now, &values[count..])" "self.update(&observations[i], &now, &vec![0.0; values.len() - count])"
try MeanEstimation src/dsst.rs "let (t, y) = self.step.at(date.since(start), self.motion);" "let (t, y) = (date.since(start), self.step.at(date.since(start), self.motion).1);"
try MeanEstimation src/dsst.rs "changing_terms(self.motion.start.shifted(self.step.t0), &first(&self.step.y0), " "changing_terms(self.end, &first(&self.step.y1), "
try MeanEstimation $m "self.ellipse(found).map(|_| (date, found, values))" "Ok((date, found, values))"
few="40 zonal 6 with parameters,zonal 6 of other"
try MeanEstimation $m "before.copy_from_slice(&values[..count]);" ""
try MeanEstimation $m "*x = g.at((*x - g.value) / g.scale + change);" "*x = g.at(g.start + change);"
try MeanEstimation $m "*x = now[i] - dot(&by_elements, before);" "*x = now[i];"
try MeanEstimation $m "std::mem::replace(columns, change.transition.parameters.clone())" "change.transition.parameters.clone()"
try MeanEstimation $m "attraction.map_or(model.forces.mu, |k| values[k])" "model.forces.mu"
try MeanEstimation $m "Anomaly::Mean), nominal.mu);" "Anomaly::Mean), self.model.forces.mu);"
try MeanEstimation $m "map(|d| Guess::from(&d))" "map(|d| Guess { start: 0.0, ..Guess::from(&d) })"
try MeanEstimation $m "MeanModel { forces: named.forces(), ..*self }" "MeanModel { forces: self.forces, ..*self }"
try MeanEstimation src/dsst.rs "(self.forces.mu, self.central) = (value, [value; 2]);" "self.central = [value; 2];"
few="40 extended: sunlight with parameters,extended: Harris-Priester drag with parameters"
try MeanEstimation $m "change.terms.parameters.iter().map(|p| p[i])" "change.terms.parameters.iter().map(|_| 0.0)"
try MeanEstimation src/dsst/named.rs "factor(LIGHT_FACTOR, light.factor)" "coefficient(LIGHT_FACTOR, 1.0, light.factor)"
try MeanEstimation src/dsst/named.rs "Driver::of(name, reference, COEFFICIENT, Driver::FREE)" "Driver::of(name, reference, COEFFICIENT, Driver::POSITIVE)"
try MeanEstimation src/dsst.rs "self.set(then);" ""
try MeanEstimation src/dsst/surface.rs "(drag.factor, drag.coefficient) = (factor, coefficient);" "(drag.factor, drag.coefficient) = (1.0, coefficient);"
try MeanEstimation src/dsst/surface.rs "(light.factor, light.reflection) = (factor, coefficient);" "(light.factor, light.reflection) = (1.0, factor * coefficient);"
few="100 extended: all 6x6 with parameters"
try MeanEstimation src/dsst/named.rs "Driver::of(name, reference, ATTRACTION, Driver::POSITIVE)" "Driver::of(name, reference, ATTRACTION, Driver::FREE)"
try MeanEstimation src/dsst.rs "if parameter == Parameter::Attraction(*body) { *gm = value; }" "let _ = (&body, &gm);"
try MeanEstimation src/dsst/surface.rs "(Parameter::CentralAttraction, _) => self.force.mu = value," "(Parameter::CentralAttraction, _) => (),"
few="30 extended: all 4x4 of other attraction with parameters"
try MeanEstimation src/dsst.rs "starting(Averaged::with(forces.joined(), date, state)" "starting(Averaged::with(forces, date, state)"
few="10 sunlight with parameters"
few="30 extended: all 6x6"
try MeanEstimation $m "if elements[0] < 0.0 { elements[0] = 0.0; }" ""
few=
try MeanEstimation $m "if self.point.len() > 6 => return Err(Error::new(Hipparchus::DimensionsMismatch, [6_i32.into()" "if self.point.len() > 7 => return Err(Error::new(Hipparchus::DimensionsMismatch, [6_i32.into()"
few=
m=src/measurements/forced.rs
few="40 zonal 6,Moon"
try MeanBatch $m "if SECOND { self.d / (v * 2.0) } else { (v + v).inverse() * self.d }" "(v + v).inverse() * self.d"
try MeanBatch $m "* (inverse * inverse) }" "* inverse * inverse }"
try MeanBatch $m "h: [-d * w[1], d * w[0]], rates" "rates"
try ForcedShift $m "if !has_other_forces(value(p), value(acceleration), mu) { return Ok(orbit); }" ""
try MeanBatch $m "Rates { of: Some(of), place }" "Rates { of: Some(of), place: None }"
try MeanBatch $m "Rates { of: Some(of), place: None }" "Rates { of: Some(of), place: Some((p, v)) }"
try MeanBatch $m "orbit.mean_motion() + x * ax + y * ay + z * az" "x * ax + y * ay + z * az + orbit.mean_motion()"
try MeanBatch $m "let of = [axis.d, ex, ey, " "let of = [whole.rates?.of?[0], ex, ey, "
try MeanBatch $m "(-wy).by(above).d, wx.by(above).d" "whole.rates?.of?[3], whole.rates?.of?[4]"
try ForcedShift $m "p.scale(number(-self.mu) / (r2.sqrt() * r2))" "p.scale((r2.sqrt() * r2).inverse() * -self.mu)"
try ForcedShift $m "/ rows[col][col]; }" "* rows[col][col].inverse(); }"
try ForcedShift $m "let l = -ratio / sqrt_mu_a;" "let l = -(ratio * sqrt_mu_a.inverse());"
try MeanBatch $m "longitude - self.mean_motion()" "longitude"
try ForcedShift $m "wz.plus(1.0)" "wz.plus(1.0 + f64::EPSILON)"
try ForcedShift $m "x[col] = x[col] / rows[col][col];" "x[col] = x[col] * rows[col][col].inverse();"
try ForcedShift src/measurements/partials.rs "{ e.anew() }" "{ e }"
try ForcedShift src/measurements/partials.rs "Some(a) => e.pushed_position(a, dt)," "Some(a) => Some(e.pushed(a, dt)?.given()?.0),"
try ForcedShift src/measurements/ellipse.rs "one / (hx2.plus(1.0) + hy2)" "(hx2.plus(1.0) + hy2).inverse()"
try ForcedShift src/measurements/ellipse.rs "(-e2).plus(1.0).sqrt()" "((-e_cos.square()).plus(1.0) - e_sin.square()).sqrt()"
try ForcedShift src/orbits/smooth.rs "-> Self { self + b }" "-> Self { (self - T::from(self.value())) * (1.0 + f64::EPSILON) + (self.value() + b) }"
try MeanBatch src/measurements/partials.rs "if self.extra.is_some() { Ok(self.extra) } else { e.extra() }" "Ok(self.extra)"
try MeanBatch src/measurements/passage.rs "if self.steps[1] == 0.0 { Ok(there) } else { there.after(self.steps[1]) }" "there.after(self.steps[1])"
try MeanBatch src/measurements/correction/atmosphere.rs "if dt == 0.0 { *satellite } else { satellite.after(dt)? }" "satellite.after(dt)?"
try MeanBatch src/measurements/correction/atmosphere.rs "local(there.by_elements().0)" "local(there.position)"
try MeanBatch src/measurements/correction/ends.rs "let r = s.by_elements().0.norm();" "let r = s.position.norm();"
try MeanBatch src/measurements/correction/ends.rs "offset: -satellite.by_elements().0" "offset: -satellite.position"
try MeanBatch src/measurements/correction/angles.rs "let (itrf, position) = (|date| case.earth.gcrf_to_itrf(date, None).rotation, state.by_elements().0);" "let (itrf, position) = (|date| case.earth.gcrf_to_itrf(date, None).rotation, state.position);"
try MeanBatch src/measurements.rs "e.from_place = true;" "e.from_place = e.extra.is_some();"
try MeanBatch src/measurements.rs "(extra.scale(dt * dt / 2.0) + p, extra.scale(dt) + v)" "(p, extra.scale(dt) + v)"
m=src/estimation/mean_batch.rs
try MeanBatch $m ".filter(|&&dt| dt != 0.0)" ""
try MeanBatch src/estimation/batch.rs "{ 0.0 - r }" "{ -r }"
try Estimation src/estimation/batch.rs "(sum / self.used as f64)" "(sum / rows.iter().filter(|r| !left_out[r.0]).count() as f64)"
few="40 sunlight,all 6x6"
try MeanBatch $m "self.averaged.take()" "None"
try MeanBatch src/dsst/follow.rs "given = kind;" ""
few="40 zonal 6,Moon,J2 squared"
try MeanBatch src/dsst/follow.rs "if start == end { continue; }" ""
few="34 zonal 6,Moon"
try MeanBatch src/dsst/osculating.rs "if dates.last() == Some(date)" "if false"
few="40 zonal 6 in equal steps"
try MeanBatch src/dsst/follow.rs "start = if done.t == span { end } else { start.shifted(done.t) };" "start = end;"
few="30 all 4x4 of other attraction with parameters"
try MeanBatch $m "named.join();" ""
few="60 zonal 6 of other attraction,zonal 6 of other attraction with parameters,Moon with parameters"
try MeanBatch $m "Averaged::with(self.forces, start, &state)" "Averaged::with(Forces { mu: self.orbits.forces.mu, ..self.forces }, start, &state)"
try MeanBatch $m "scales(state, forces.mu, *scale)" "scales(state, attraction(forces), *scale)"
try MeanBatch $m "averaged.set(p, value);" ""
few=
f=src/dsst.rs
try MeanPartials $f "|| q2 + p2 + one)" "|| one + q2 + p2)"
try MeanPartials $f "|| (x.a / radius).inverse())" "|| T::constant(radius) / x.a)"
try MeanPartials $f "x.a.abs() * (r2 * r2) * 0.75" "x.a.abs() * (r2 * r2 * 0.75)"
try MeanPartials $f "add(Source::Earth, newtonian(&x, parameter(Parameter::CentralAttraction, self.forces.mu, parameters)));" ""
try MeanPartials $f "add(Source::Earth, newtonian(&x, parameter(Parameter::CentralAttraction, self.forces.mu, parameters)));" "add(Source::Earth, newtonian(&x, Gradient::constant(self.forces.mu)));"
f=src/dsst/zonal.rs
try MeanPartials $f "|| last + by_a + by_e)" "|| by_a + by_e + last)"
try MeanPartials $f "|| e * chi3 * slope * g)" "|| e * chi3 * g * slope)"
f=src/dsst/tesseral.rs
try MeanPartials $f "ul * x.h * c.b_ab1" "x.h * c.b_ab1 * ul"
try MeanPartials $f "return [x.a * f64::NAN; 6] }" "return [T::constant(f64::NAN); 6] }"
f=src/dsst/third_body.rs
try MeanPartials $f "|| (r / gm).inverse()" "|| gm / r"
try MeanPartials $f "|| x.inverse() * i as f64" "|| T::constant(i as f64) / x"
f=src/dsst/coefficients.rs
try MeanPartials $f "|| q * gamma * f)" "|| gamma * f * q)"
try MeanPartials $f "|| a[0] * b[0] + a[1] * b[1])" "|| T::combine(a, b))"
try MeanPartials $f "|| p.value_and_slope_at(x))" "|| plain_value_and_slope(p, x))"
try MeanPartials src/dsst/term.rs "Self { v, ..self }" "Self::constant(v)"
try MeanPartials src/dsst/osculating.rs "let longitudes = [v[5], eccentric, true_];" "let longitudes = [v[5], eccentric, eccentric];"
f=src/dsst.rs
try MeanPartials $f "slope[i] = dot(&partials.elements[i], y) + own[i];" "slope[i] = (0..6).fold(own[i], |s, k| s + partials.elements[i][k] * y[k]);"
try MeanPartials $f "for some in groups { all.parameters.extend(of(some).parameters); }" "for some in groups { all.parameters.extend(of(&parameters[..some.len()]).parameters); }"
try MeanPartials $f "for (s, &rule) in self.surface.iter_mut().zip(&rules) { s.rule = rule; }" ""
try MeanPartials $f "*gm, parameters), central(*mu), self.forces.position(e, *b, moment, date).into())); }" "*gm, parameters), T::constant(*mu), self.forces.position(e, *b, moment, date).into())); }"
try MeanPartials $f "&mean.derivatives(kind, wanted[*i], y)" "&mean.derivatives(kind, end, y)"
try MeanPartials $f "averaged.changing_terms(date, &state, parameters).partials(date, &state)" "averaged.changing_terms(date, &state, &[]).partials(date, &state)"
try MeanPartials $f "Averaged::with(forces.joined(), start, state);" "Averaged::with(forces, start, state);"
f=src/dsst/surface.rs
try MeanPartials $f "|| one - (beta2 + m2 * (h2 + one)))" "|| one - beta2 - m2 * (h2 + one))"
try MeanPartials $f "|| (x.a * x.b / *radius).inverse())" "|| T::constant(*radius) / (x.a * x.b))"
try MeanPartials $f "|| (n * n * x.a / 2.0).inverse())" "|| (n * (n * x.a) / 2.0).inverse())"
try MeanPartials $f "|| (size.inverse() * self.mu).sqrt() / size)" "|| self.n)"
try MeanPartials $f "|| x.h * sin + x.k * cos + one)" "|| one + x.h * sin + x.k * cos)"
try MeanPartials $f "- cc * dd * 2.0 + m4 * k2 * 4.0 - b2 * 4.0)" "+ m4 * k2 * 4.0 - cc * dd * 2.0 - b2 * 4.0)"
try MeanPartials $f "reach.limits(at.x, T::true_longitude(at.longitude, at.x.k, at.x.h))" "reach.limits(at.x, at.longitude)"
f=src/dsst/roots.rs
try MeanPartials $f "first * first + second * second - p)" "first * first - p + second * second)"
# the roots are equal for a circle
try MeanElements $f "(z * 0.5 * (z * 0.5) - e).at_least(0.0)" "(z * 0.5 * (z * 0.5) - e)"
try MeanPartials $f "(-(b / (a * 3.0))," "(-(b / a / 3.0),"
f=src/dsst/push.rs
try MeanPartials $f "(density * coefficient * (area / 2.0))" "(density * (coefficient * (area / 2.0)))"
try MeanPartials $f "* (1.0 / push.mass) * area" "* (area / push.mass)"
try MeanPartials $f "one / (hx2 + one + hy2)" "one / (hx2 + hy2 + one)"
try MeanPartials $f "factor * (c - beta * ex * e_cos)" "factor * (c - beta * (ex * e_cos))"
try MeanPartials $f "position(|&p| p == which)" "position(|&p| p == which && p != Parameter::LightFactor)"
m=src/dsst/course.rs
try MeanEvents $m "?.through(new.orbit.variables, averaged.mu()).and_then(|o| Orbit::of(&o))?" "?"
try MeanEvents $m "fn whole(&self) -> bool { self.equations.is_some() }" "fn whole(&self) -> bool { false }"
try MeanEvents src/propagation/ode.rs "if self.whole { 0 } else { self.quiet() }" "MAIN"
try MeanEvents src/propagation/ode.rs "if self.whole || since == 0.0 || left == 0.0" "if since == 0.0 || left == 0.0"
try MeanEvents src/propagation/ode.rs "let lost = every_point && step.is_lost(P::CONTROLLED);" "let lost = false;"
try MeanEvents src/propagation/ode.rs "self.y1[..controlled].iter()" "self.y1.iter()"
try MeanEvents $m ".keep(averaged.tesseral.as_ref())" ".keep(None)"
try MeanEvents $m "self.latest = Some((t, [elements, there]));" "self.latest = Some((t, [mean, there]));"
try MeanEvents $m "orbit = converted(averaged, new.date, orbit, new.mass, SEARCH)?.through(" "orbit = orbit.through("
try MeanEvents $m "for (s, r) in slope.iter_mut().zip(rates) { *s += r; }" "slope[..7].copy_from_slice(&rates);"
try MeanEvents $m "w.watching.restart(new.map_or(event.t, |n| n.0));" ""
try MeanEvents $m "Some(elements[0]), ELEMENTS" "Some(1.1 * elements[0]), ELEMENTS"
try MeanEvents $m "if y[6] <= 0.0 { self.lose(no_mass(y[6])); }" ""
try MeanEvents $m "w.effects[event.event].is_none()" "false"
m=src/dsst/osculating.rs
try MeanEvents $m "(date >= self.from) => &self.now" "(date > self.from) => &self.now"
try MeanEvents $m "_ if self.forward == (date >= self.from) => &self.now" "_ if !self.forward || date >= self.from => &self.now"
try MeanEvents $m "if self.kept { return; }" ""
try MeanEvents $m "averaged.restart(date, &mean.state(mass), true)?;
        let updated = averaged.osculating_now(date, &mean, mass)?;" ""
try MeanEvents src/dsst.rs "let date = if done.t == duration { end } else { start.shifted(done.t) };" "let date = end;"
try MeanEvents src/events/watching.rs "effect.applied(&flight::State { date: view.date, orbit, mass }, &view, forward)" "effect.applied(&flight::State { date: view.date, orbit, mass }, &view, true)"
m=src/dsst/field.rs
try MeanForces $m "wanted(m), |n, m" "wanted(m) && n < degree, |n, m"
try MeanForces $m "self.outside = inside.is_err();" "self.outside = false;"
try MeanForces src/dsst/push.rs "Instant::from(push.date), p.0" "Instant::from(push.date), v.0"
try MeanForces $m "self.date = Some(date);" "self.date.get_or_insert(date);"
m=src/dsst/zonal.rs
try MeanForces $m "field.at(date, |_| true);" ""
m=src/propagation/icgem.rs
try MeanForces $m 'part.trend = drift.map(|d| d * f);' 'part.trend = drift.map(|d| d / JULIAN_YEAR * factor(i));'
try MeanForces $m "*cs = cs.map(|x| f * x);" ""
try GravityFile $m "find(|w| w.0 == of)" "find(|w| w.0[1] == of[1])"
try GravityFile $m "find(|x| x.0 == reference)" "find(|_| true)"
try MeanForces src/dsst.rs "f.at(date, |m| m == 0)" "f.at(Epoch::J2000, |m| m == 0)"
try MeanForces src/dsst/tesseral.rs "rates<T: Term>(&mut self, date: Epoch, x: &Auxiliary<T>, mu: T, axes: [Triple<T>; 3]) -> [T; 6] {
        let place = Place::new(self.field.at(date, |m| m > 0)" "rates<T: Term>(&mut self, date: Epoch, x: &Auxiliary<T>, mu: T, axes: [Triple<T>; 3]) -> [T; 6] {
        let place = Place::new(self.field.at(date, |m| m > 1)"
m=src/crd.rs
try Crd $m "Value::Whole((f.whole(i)? == 1) as i32)" "Value::Whole(f.whole(i)?)"
try Crd $m "date.since(start) < -36000.0" "date.since(start) < 0.0"
try Crd $m "known(f.number(7)? * PICO, -PICO)" "f.number(7)? * PICO"
try Crd $m "f.number(2)? * 1.0e-3, temperature" "f.number(2)? / 1000.0, temperature"
try Crd $m "partition_point(|w| w.date <= date)" "partition_point(|w| w.date < date)"
try Crd $m "if x == -unit { f64::NAN }" "if x == -1.0 { f64::NAN }"
try Crd $m "let Some(last) = pass.ranges.last()" "let Some(last) = pass.ranges.first()"
try Crd $m ".replace(\" -na\", \" NaN\")" ""
try Crd $m "x * before + y * after" "x + (y - x) * after"
m=src/gnss/ambiguity.rs
try GnssProcessing $m "diagonal[i] -= l * l * inverse;" "diagonal[i] -= l * (l * inverse);"
try GnssProcessing $m "diagonal[i] -= l * l * d;" "diagonal[i] -= l * l * d * (1.0 + f64::EPSILON);"
try GnssProcessing $m "if times > 0.0 {" "if times != 0.0 {"
try GnssProcessing $m "distances[count - 1] * 1.1" "distances[count - 1] * 1.2"
try GnssProcessing $m "radius = distance;" "radius = found[found.len().min(count) - 1].distance;"
try GnssProcessing $m "if seen >= count { found.pop(); }" "if seen >= count { found.remove(0); }"
try GnssProcessing $m "1.0 / (2.0 * d[0]) - 1.0)" "1.0 / (2.0 * d[0])) - 1.0"
try GnssProcessing $m ".distance <= ratio)" ".distance < ratio)"
try GnssProcessing $m "let mut gaps: Vec<f64> = estimates.iter().zip(integers).map(|(e, &z)| e - z as f64)" "let mut gaps: Vec<f64> = estimates.iter().zip(integers).map(|(e, &z)| e - (z as f64 + 1e-15))"
try GnssProcessing $m "sum + cross(i, k) * x[k]" "sum + cross(i, k) * (x[k] * (1.0 + f64::EPSILON))"
try GnssProcessing $m "frac.as_bytes()[2] >= b'5'" "frac.as_bytes()[2] > b'5'"
try GnssProcessing $m "wavelength.to_bits());" "(wavelength as f32 as f64).to_bits());"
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
try GnssAttitude $m "let dt = sure(solve_to(approach, (found[0], found[1]), accuracy(1.0e-3), 100), &lost)?;" ""
try GnssAttitude $m "if distance <= self.trust[0]" "if distance <= 2.0 * self.trust[0]"
try GnssAttitude $m "end.shifted(margin).since(self.date).abs()]" "end.since(self.date).abs()]"
try GnssAttitude $m "self.nodes[middle].red = false;" "self.nodes[parent].red = false;"
try GnssAttitude $m "to_radians(0.07)" "to_radians(0.06)"
try GnssAttitude $m "beta > 0.0 && beta < bias" "beta < bias"
try GnssAttitude $m "last / angle < 0.0 || last / angle > 1.0" "last / angle > 1.0"
try GnssAttitude $m "accuracy(1.0e-8), 50" "accuracy(1.0e-6), 50"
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
try GpsSubFrame $m "Err(invalid(page))" "Err(invalid(number))"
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
try Force src/atmosphere/mod.rs "Known::Table(t) => t.at(date).ok()" "Known::Table(t) => t.at(date.shifted(1e-3)).ok()"
try Force src/propagation/mod.rs "chain(light).chain(more)" "chain(more).chain(light)"
try Force src/propagation/mod.rs "let inside = g.is_nan() && (matches!(force, Force::Solar(_)) || force.ends_inside());" "let inside = false;"
try Force src/forces/spans.rs "self.later.iter().map(|s| s.0).collect()" "self.later.iter().map(|s| s.0.shifted(1e-6)).collect()"
try Force src/forces/spans.rs ".rev().find(|s| s.0 <= date)" ".find(|s| s.0 <= date)"
m=src/forces/empirical.rs
try Force $m "fold(0.0, |sum, &k| sum + (sum * dt + parameter(k)))" "fold(0.0, |sum, &k| sum * dt + parameter(k))"
try Force $m "multiple as f64 * TAU / period" "multiple as f64 * (TAU / period)"
m=src/forces/engine.rs
try Force $m "flow: -cost.of(unit.scale(thrust)) / (G0 * isp)" "flow: cost.of(unit.scale(thrust)) * (-1.0 / (G0 * isp))"
try Force $m "q.apply_inverse(vector.normalize()).scale(size / mass)" "q.apply_inverse(vector).scale(1.0 / mass)"
try Force $m "Some(increasing == forward)" "Some(increasing)"
try Force $m "(true, 1) => Some(!forward)" "(true, 1) => Some(false)"
try Force $m "!(stop > 0.0)" "true"
try Force $m "return if now == 0.0 {" "return if false {"
try Force $m "if now == 0.0 { return g(0, later(0)) > 0.0 && forward; }" ""
m=src/forces/small.rs
try Force $m "            Variables::Equinoctial(_) => Err(no_argument(Origin::Longitude)),
            _ => Ok(())," "            _ => Ok(()),"
try Force $m "-1.5 * (mu / a).sqrt() / (a * a)" "-1.5 * mean_motion(a, mu) / a"
try Force $m "let dt = 1.0e-5 /" "let dt = 1.0e-4 /"
try Force $m "self.drift * (by[0][3] * dt - self.along(&first))" "self.drift * by[0][3] * dt - self.drift * self.along(&first)"
m=src/propagation/partials/mod.rs
try Partials $m "(0..6).fold(extra[i], |sum, k| sum + factor[i][k] * c[k])" "extra[i] + (0..6).fold(0.0, |sum, k| sum + factor[i][k] * c[k])"
try Partials $m "if self.epoch { None } else {" "if false { None } else {"
try Partials $m "if epoch || variables ==" "if variables =="
try ForcePartials $m "((edge.v - g).abs() < SAME).then_some" "true.then_some"
m=src/propagation/partials/forces.rs
try Partials $m "d[0] * v.x + d[1] * v.y + d[2] * v.z" "d[2] * v.z + d[1] * v.y + d[0] * v.x"
try Partials $m "linear_combination([gm, -gm], [sat.0[i].d[k], earth.0[i].d[k]])" "gm * (sat.0[i].d[k] - earth.0[i].d[k])"
m=src/propagation/partials/forces.rs
try ForcePartials $m "whole: parameters.contains(&Parameter::Epoch)" "whole: true"
try ForcePartials $m "(1.0 / mass) * light.area * light.reflection" "(1.0 / mass) * (light.area * light.reflection)"
m=src/propagation/partials/pointing.rs
try ForcePartials $m "if moving { a * b.inverse() } else { a / b }" "a / b"
try ForcePartials $m "Attitude::Fixed(q) => [q.q0," "Attitude::Fixed(q) => [-q.q0,"
m=src/forces/partials/craft.rs
try ForcePartials $m "if f.v < f64::EPSILON / 2.0 { return axis.orthogonal().into(); }" ""
try ForcePartials $m "-(k * d)]" "-(k * d.v)]"
try ForcePartials $m "plus(dot * panel.reflection / pressure, -(diffuse / 3.0))" "(dot * panel.reflection / pressure - Gradient::constant(diffuse) * (1.0 / 3.0))"
try ForcePartials src/forces/partials/mod.rs "DRAG_FACTOR => Parameter::DragFactor," "DRAG_FACTOR => Parameter::DragCoefficient,"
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
try ForcePartials $m "vector.normalize().rotate_back(q).scale(norm / x.mass())" "vector.rotate_back(q).scale(Gradient::constant(1.0 / x.at.mass))"
try ForcePartials $m "if norm.v == 0.0 {" "if false {"
try ForcePartials $m "Triple::from(turning).cross(x.v)" "Triple::from(turning).cross(x.at.v.into())"
try ForcePartials src/events/mod.rs "| Self::Night { .. } => true" "=> true"
try ForceEstimation $m "6 + chosen + x.with_mass as usize > 8" "6 + chosen > 8"
try ForceEstimation $m "6 + chosen + x.with_mass as usize > 8" "6 + chosen + x.with_mass as usize > 7"
try ForcePartials $m "6 + chosen + x.with_mass as usize > 8" "6 + chosen + x.with_mass as usize > 9"
try ForcePartials $m "Triple::<Gradient<3>>::variables(0, x.at.p).0" "Triple::<Gradient<3>>::variables(0, x.at.p + Vector3::PLUS_I.scale(1.0e-9)).0"
try ForcePartials src/propagation/partials/air.rs "Gradient { v: rho.v, d: from_fn(|i| if i < 3 { rho.d[i] } else { 0.0 }) }" "Gradient { v: rho.v, d: from_fn(|i| if i < 2 { rho.d[i] } else { 0.0 }) }"
try ForceEstimation src/propagation/partials/mod.rs "variation.partials.with_mass = true;" ""
try ForceEstimation $m "Thrust::Basic { flow, .. } => x.own(&self.shared, 1, flow)" "Thrust::Basic { flow, .. } => x.own(&self.shared, 0, flow)"
try ForceEstimation src/propagation/partials/forces.rs "if e.has(force, *p) { self.flow" "{ let _ = p; self.flow"
try ForceEstimation $m "self.vector(x).norm() * flow" "Gradient::constant(self.flow(x.at.date) * flow.signum().abs())"
m=src/forces/partials/craft.rs
try ForceEstimation $m "/ x.mass())" "/ Gradient::constant(x.at.mass))"
try ForceEstimation $m "(x.mass() * 2.0)" "Gradient::constant(x.at.mass * 2.0)"
try ForceEstimation $m "force.scale(x.mass().inverse())" "force.scale(Gradient::constant(1.0 / x.at.mass))"
m=src/propagation/partials/mod.rs
try ForcePartials $m "v.scale(coasting(p, v, self.forces.mu))" "v"
try ForcePartials $m "self.work.with_rate = true;" ""
try ForcePartials src/math/gradient.rs "Self::from(spin.rate).0, time" "Self::from(-spin.rate).0, time"
try ForceEstimation $m "+ by_mass[i] * m[6 + k] + extra[i]" "+ extra[i]"
try ForceEstimation $m "matrix[6 * (3 + i) + j] += by_mass[i] * m[j];" ""
try ForceEstimation $m "sum + jump.0[3] * jump.1[k]" "sum + 0.0 * jump.1[k]"
m=src/propagation/partials/forces.rs
try ForceEstimation $m "let factor = Gradient::<1>::variable(0, mass).inverse()" "let factor = -Gradient::<1>::variable(0, mass).inverse()"
try ForceEstimation $m "Gradient::constant((relative.norm() * (rho" "Gradient::constant(-(relative.norm() * (rho"
try ForceEstimation $m "Gradient::constant(norm.v) / Gradient::<1>::variable(0, mass)" "Gradient::constant(-norm.v) / Gradient::<1>::variable(0, mass)"
# Check switching functions even far from a crossing.
CASES="1000 extreme 0 samples"
try Event src/events/scene.rs "(1.0 / (1.0 - sp * sp * e2).sqrt()) * earth.radius" "earth.radius / (1.0 - sp * sp * e2).sqrt()"
try Event src/events/measures.rs "dot.over(product)" "dot.over(Dual::constant(product.v))"
try Event src/events/measures.rs "if dot.v >= 0.0 { rate } else { -rate }" "rate"
try Event src/bodies.rs "Dual { v: x, d: 2.0 } * (1.0 / self.duration)" "Dual { v: x / self.duration, d: 2.0 / self.duration }"
CASES="500 radio 0 samples"
try Event src/ffi/events.rs "Some(Refraction::itu_p834(self.double()?))" "Some(Refraction::itu_p834(self.double()? + 0.01))"
CASES="500 polygon 0 samples"
try Event src/events/measures.rs "Self::Region(shape) => shape.offset(sight, radius)" "Self::Region(shape) => shape.offset(sight, -radius)"
try Event src/ffi/events.rs "with_cap(&region, cap, margin)" "with_cap(&region, cap, -margin)"
CASES="500 planet 0 samples"
try Event src/events/scene.rs "return e.position_in((*b).into(), frame, Moment::new(self.date));" "return e.position(*b, Moment::new(self.date));"
CASES="500 adaptive 0 samples"
try Event src/events/live.rs "(TAU - fast::normalize_angle(mean, PI)) / n" "(TAU + fast::normalize_angle(mean, PI)) / n"
try Event src/events/intervals.rs "(fast::normalize_angle(mean_anomaly, TAU) - PI)" "(fast::normalize_angle(mean_anomaly, TAU) + PI)"
try Event src/events/live.rs "delta / (spin + vp / rp)" "delta / (spin + vp / rp * 1.001)"
# At an apside the checks may stop advancing. Compare the date of the failure as well.
CASES="250 adaptive"
JAVA_OPTS="${JAVA_OPTS:--Xmx2g} -Dcase=67" try Event src/propagation/events.rs "if here.0 == last.0 { return Err(Lost::endless(last.0)); }" "if here.0 == last.0 { return Err(Lost::endless(to.0)); }"
CASES="500 handlers"
try Event src/events/handlers.rs "e.change != Change::Stopped" "true"
try Event src/events/handlers.rs "n.wrapping_add(1)" "n.wrapping_add(2)"
try Event src/events/handlers.rs "self.events.iter().rev().find" "self.events.iter().find"
try Event src/events/handlers.rs "(true, true) => Self::Stop" "(true, true) => Self::Continue"
try Event src/events/handlers.rs "(true, false) if restart(false)" "(true, false) if false"
unset CASES
m=src/events/driven.rs
try Event $m "if limit == Limit::Duration { fast::max(value, 0.0) } else { value }" "value"
try Event $m "self.value(limit) - old" "value - old"
try Event $m "Stop => [(Median, 0.5 * delta), (Duration, delta)]" "Stop => [(Median, delta), (Duration, delta)]"
try Event $m "let mut dates = vec![self.start, self.stop];" "let mut dates = self.dates().to_vec();"
try Event $m "threshold: 1.0e-10" "threshold: 1.0e-6"
m=src/events/live.rs
try Event $m "is_none_or(|k| k.0 != year)" "is_none()"
try Event $m "if *below { point.altitude = 0.0; }" ""
m=src/events/zone.rs
try Event $m "if crude - self.margin > fast::max(self.margin.abs(), 0.01) { return crude - self.margin; }" ""
try Event $m "self.boundary.offset(p) - self.margin" "self.boundary.offset(p) + self.margin"
try Event $m "let n = (edge.length * body.radius / step).ceil();" "let n = (edge.length * body.radius / step).floor();"
try Event $m "Aiming::diverted(cap.centre.opposite())" "Aiming::diverted(cap.centre)"
try Event $m "points.extend(Tessellator" "points = Vec::new(); points.extend(Tessellator"
try Event $m "< -0.01 { return PI; }" "< 0.01 { return PI; }"
try Event $m "if sight.dot(*zenith) <= 0.0" "if true"
m=src/math/sphere/boundary.rs
try Event $m "if inside == Some(true) { closest.offset = -closest.offset; }" ""
try Event $m "self.approach(far, p, closest, inside);" ""
try Event $m "if distance < closest.offset {" "if true {"
try Event $m "if parts().any(|a| holds" "if parts().all(|a| holds"
try Event $m "for (side, arcs) in sides.iter().enumerate() {" "for (side, arcs) in sides.iter().enumerate().take(1) {"
try Event src/math/sphere/outline.rs "self.edges[previous].length += self.edges[next].length;" ""
m=src/math/sphere/tree.rs
try Event $m "(self.nodes[m].plus, self.nodes[inner].parent) = (inner, Some(m));" ""
try Event $m "let other = self.copy(None, other, false);" "let other = self.copy(None, other, true);"
try Event $m "let (p, m) = if below { (child, other) } else { (other, child) };" "let (p, m) = (child, other);"
try Event $m "Some(cut_plus.unwrap_or(Cut::none(circle)))" "Some(Cut::none(circle))"
try Event $m "Step::Split(minus, sub_minus), Step::Split(plus, sub_plus)]" "Step::Split(plus, sub_plus), Step::Split(minus, sub_minus)]"
try Event $m "let (inner, other) = if below { (plus, minus) } else { (minus, plus) };" "let (inner, other) = (plus, minus);"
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
try Sp3 $m "NO_SATELLITE => f64::NAN" "NO_SATELLITE => 0.0"
m=src/sp3/splice.rs
try Sp3 $m "if let Some(i) = common" "while let Some(i) = common"
try Sp3 $m "sorted.dedup_by_key(|f| f.header.first);" ""
try Sp3 $m "a.max(b)" "a.min(b)"
try Sp3 $m "overlap = start" "overlap |= start"
try Sp3 $m "0.001 * self.interval" "-0.001 * self.interval"
try Sp3 $m "s.start..s.end - drop" "s.start..if s.end == from.samples.len() { s.end - drop } else { s.end }"
try Sp3 $m "if *bases == self.header.bases { 0 }" "if true { 0 }"
try Sp3 $m "all.header.epochs -= drop as usize;" ""
try Sp3 src/sp3.rs "\"FIT\" | \"EST\" | \"BHN\" => OrbitType::Fit" "\"FIT\" | \"EST\" => OrbitType::Fit"
m=src/ccsds/stream.rs
try MessageStream $m "\"TDR\" => \"GTOD\"" "\"TDR\" => \"TDR\""
try MessageStream $m "{:0width\$}" "{:width\$}"
try MessageStream $m "metadata.useable = [None; 2];" ""
try MessageStream $m "\"USEABLE_START_TIME\", \"USEABLE_STOP_TIME\"] { a." "\"USEABLE_STOP_TIME\"] { a."
try MessageStream $m "stream.out.schema = false;" ""
try MessageStream $m "\"NEXT_MESSAGE_EPOCH\", \"TIME_SPAN\"]" "\"NEXT_MESSAGE_EPOCH\"]"
try MessageStream $m "Value::Choice(\"UTC\")" "Value::Choice(\"TAI\")"
try MessageStream $m "n as i32 - 1" "n as i32"
try MessageStream $m "self.out.end_too_early();" "self.out.exit(); self.out.exit(); self.out.end();"
try MessageStream $m ".or(m.metadata.text(\"OBJECT_DESIGNATOR\"))" ""
try MessageStream $m "stream.out.comments(&s.comments);" ""
try MessageStream $m "if !orbits { None } else if" "if false { None } else if"
try MessageStream $m "s.derivatives == 2)" "true)"
try MessageStream $m "oem_writer::write_covariances(&mut stream.out, &m.covariances)?;" "let _ = m;"
try MessageStream $m "(self.mu, self.crossings) = (span.mu, 0);" "self.mu = span.mu;"
try MessageStream $m "self.z < 0.0 && z >= 0.0" "self.z < 0.0 && z > 0.0"
try MessageStream $m "if kind == \"KEPLERIAN\" {" "if kind != \"KEPLERIAN\" {"
try MessageStream $m "k.a * (1.0 - (k.ex * k.ex + k.ey * k.ey))" "k.a * (1.0 - k.ex * k.ex - k.ey * k.ey)"
try MessageStream $m "k.hy, k.hx" "k.hx, k.hy"
try MessageStream $m "FRAC_PI_2 - v.angle(g.zenith())" "(v.dot(g.zenith()) / v.norm()).asin()"
m=src/math/sphere/boundary.rs
try FieldOfView $m "circle.at(normalize_angle(phase, PI))" "circle.at(normalize_angle(normalize_angle(phase, PI), PI))"
m=src/math/sphere.rs
try FieldOfView $m "y: -self.y, ..self }" "y: self.y, ..self }"
m=src/events/field_of_view.rs
try FieldOfView $m "let delta = e.length / f64::from(n);" "let delta = e.length * (1.0 / f64::from(n));"
try FieldOfView $m "(e.length / step).ceil()" "(e.length / step).round()"
try FieldOfView $m "points(line, step).into_iter().rev()" "points(line, step).into_iter()"
try FieldOfView $m "if met || matches!(kind, Beyond::Space(_)) { lines.push(line); }" "lines.push(line);"
try FieldOfView $m "{ let s = body.radius / r; s * s }" "body.radius / r"
try FieldOfView $m "center.cross(x).normalize()" "center.cross(x)"
try FieldOfView $m "half > FRAC_PI_2" "half >= FRAC_PI_2"
try FieldOfView $m "half1.max(half2)" "half1.min(half2)"
try FieldOfView $m "self.margin + radius.abs() + 0.01" "self.margin + radius + 0.01"
try FieldOfView $m "radius: center.angle(vertex)" "radius: cone"
try FieldOfView $m "Point { vector, ..Point::along(vector) }" "Point::along(vector)"
m=src/ephemeris/cpf.rs
try EphemerisFile $m ".rounded_up(60, 6)" ""
try EphemerisFile $m "if h.version != 1" "if h.version == 1"
try EphemerisFile $m "LAST: i32 = 1_000_000" "LAST: i32 = 9999"
m=src/ephemeris/iirv.rs
try EphemerisFile $m "if x > 0 { ' ' }" "if x >= 0 { ' ' }"
try EphemerisFile $m "if x >= 0.0 || n == 0 { \" \" }" "if x >= 0.0 { \" \" }"
try EphemerisFile $m "if v.day_of_year < last { year += 1; }" ""
try EphemerisFile $m "whole(after)? as f64 / 10_i64.pow(places as u32) as f64" "whole(after)? as f64 * 0.1_f64.powi(places as i32)"
m=src/orbex.rs
try Orbex $m "Rotation { q0: -q.q0, ..q }" "Rotation { q1: -q.q1, q2: -q.q2, q3: -q.q3, ..q }"
try Orbex $m "i == 5 && matches!(c, b'-' | b'.')" "i == 5"
try Orbex $m "values[i] * u)" "values[i] / (1.0 / u))"
try Orbex $m ".all(|(c, flag)| c == b' ' || c == flag)" ".all(|(c, _)| c != b'-')"
m=src/frames/eop_files.rs
try EopFiles $m "ARC_SECOND * (1.0 / JULIAN_DAY), ARC_SECOND * (1.0 / JULIAN_DAY), MILLI" "ARC_SECOND / JULIAN_DAY, ARC_SECOND / JULIAN_DAY, MILLI"
try EopFiles $m "self.from[k] >= other.from[k]" "self.from[k] <= other.from[k]"
try EopFiles $m "ut1_utc: MILLI * v[2]" "ut1_utc: v[2] / 1000.0"
try EopFiles $m "if !rapid || place.is_nan()" "if rapid || place.is_nan()"
try EopFiles $m "(entry.dx, entry.dy, entry.dd_psi, entry.dd_epsilon) = (0.0, 0.0, 0.0, 0.0);" ""
m=src/propagation/icgem/formats.rs
try GravityFile $m 'drift.map(|d| d * (1.0 / JULIAN_YEAR))' 'drift.map(|d| d / JULIAN_YEAR)'
try GravityFile $m "hour: 12, minute: 0" "hour: 0, minute: 0"
try GravityFile src/propagation/icgem.rs "if !place.is_nan() && *place != 0.0 {" "if !place.is_nan() {"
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
try EarthModels $m "(-LAPSE * altitude + 1.0 - turning(latitude))" "(1.0 - turning(latitude) - LAPSE * altitude)"
try EarthModels $m "pow(high / pressure, decrease + 1.0)" "pow(pressure / high, -(decrease + 1.0))"
try EarthModels $m "nodes[row * COLUMNS][k] = nodes[(row + 1) * COLUMNS - 1][k];" ""
try EarthModels $m "at(|c| c.pressure / c.gravity) * g" "at(|c| c.pressure)"
try EarthModels $m "[(1, 0), (0, 0), (0, 1), (1, 1)].map" "[(1, 0), (0, 0), (1, 1), (0, 1)].map"
try EarthModels $m "linear_combination([k, -s], [k, s])" "1.0 - 2.0 * s * s"
try EarthModels $m "maps[(i + 1) * MAP_ROWS - 1] = maps[(i + 1) * MAP_ROWS - 2];" ""
try EarthModels $m "cos(angle(day - 28.0)" "cos(angle(day - 29.0)"
m=src/troposphere/tabulated.rs
try EarthModels $m "saturating_sub(2)" "saturating_sub(3)"
try EarthModels $m "w <= f64::from_bits(1)" "w < 0.0"
try EarthModels $m "let rise = y[i + 1] - y[i];
    ([y[i], d[i], (3.0 * rise / w - 2.0 * d[i]" "let rise = y[i + 1] - y[i];
    ([y[i], d[i], (3.0 * (rise / w) - 2.0 * d[i]"
try EarthModels $m "x[1..4].iter().filter(|&&k| !before(v, k))" "x[1..4].iter().filter(|&&k| before(k, v))"
m=src/ionosphere/vtec.rs
try EarthModels $m "n.min(self.order)" "n.min(self.order - 1)"
try EarthModels $m "let content = if content <= 0.0 { 0.0 } else { content };" ""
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
try RelativeMotion $m "if turn == 0.0 || determinant == 0.0 { return Err(Hipparchus::SingularMatrix.into()); }" ""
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
unset CASES
# Fixed-time transfers in a frame, including absolute coordinates. Run with ControlShooting.
CASES=1
m=src/control/integration.rs
try ControlShooting $m "sum(&k, &[0., 1.])" "sum(&k, &[0., 0.999])"
try ControlShooting $m "1./6., 1./3., 1./3., 1./6." "1./6., 1./3., 1./3., 0.166"
try ControlShooting $m "(-21.+9.*Q)/392." "(-21.+9.*Q)/393."
try ControlShooting $m "f(19372.,6561.)" "f(19371.,6561.)"
try ControlShooting $m "p * (1.0 / q)" "p / q"
try ControlShooting $m "forward, steps, scale, 5." "forward, steps, scale, 6."
try ControlShooting $m "let ratio = h * sum / tolerance;" "let ratio = h * sum / (1.01 * tolerance);"
try ControlShooting $m "pow(e, -0.2)" "pow(e, -0.21)"
try ControlShooting $m "steps.max.copysign(end)" "(steps.max * 0.9).copysign(end)"
try ControlShooting $m "if cut.is_some() { first" "if false { first"
try ControlShooting $m "x * since } else" "0.99 * x * since } else"
try ControlShooting $m "q - x * 9. + 6." "q - x * 9. + 5.99"
try ControlShooting $m "833.+343.*q" "833.+342.*q"
try ControlShooting $m "87487479700./32700410799." "87487479700./32700400799."
m=src/control/equations.rs
try ControlShooting $m "if matches!(self.method, Method::Midpoint" "if false && matches!(self.method, Method::Midpoint"
try ControlShooting $m "if !self.terms.iter().any" "if false && !self.terms.iter().any"
try ControlShooting $m "self.tree.state(from, self.frame, date," "self.tree.state(from, self.frame, date.shifted(1.),"
try ControlShooting $m "if propagating && matches!(term" "if false && matches!(term"
try ControlShooting $m "Gradient::constant(gm) / (r2 * r2.sqrt())" "Gradient::constant(gm * 1.01) / (r2 * r2.sqrt())"
try ControlShooting $m "field.adjoint(gm, rotation, local, along)" "field.adjoint(gm, None, local, along)"
try ControlShooting $m "let a = base - Triple::weighted" "let a = base + Triple::weighted"
try ControlShooting $m "velocity[i] + component(i + 3)" "velocity[i] - component(i + 3)"
m=src/control/shooting.rs
try ControlShooting $m "norm() < self.tolerances[0].abs()" "norm() <= self.tolerances[0].abs()"
try ControlShooting $m "norm() < self.tolerances[1].abs()" "norm() <= self.tolerances[1].abs()"
try ControlShooting $m "y[13].abs() < self.tolerances[2].abs()" "y[13].abs() <= self.tolerances[2].abs()"
try ControlShooting $m "let unit = 1.0 / self.miss_scales[i / 3]" "let unit = 1.0 / self.miss_scales[0]"
try ControlShooting $m "if next[7].is_nan() { break; }" "if next[7].is_nan() { shot.iterations = iteration; break; }"
try ControlShooting src/ffi/control.rs "self.max_iterations.max(0) as u32" "self.max_iterations.max(2) as u32"
unset CASES
# Adjoint equations in moving frames and with no orbit. Run with Control src/control/equations.rs.
CASES="48 frames"
m=src/control/equations.rs
try Control src/control/mod.rs "Cost::Fuel { .. } | Cost::QuadraticFuel { .. } => self.switch_function(0, y) > 0.0," "Cost::Fuel { .. } | Cost::QuadraticFuel { .. } => true,"
try Control $m "for component in &mut velocity { *component += 0.0; }" ""
try Control $m "Term::Kepler(gm) => (attraction(p, gm)" "Term::Kepler(gm) => (attraction(p, gm * 0.999)"
try Control $m "self.engine.flow() * self.engine.push(y)" "0.99 * self.engine.flow() * self.engine.push(y)"
try Control $m "!tree.is_inertial(from" "false && !tree.is_inertial(from"
try Control $m "self.tree.position(parent, self.frame, date, p)" "self.tree.position(Tree::GCRF, self.frame, date, p)"
try Control $m "let mut a = Vector3::ZERO;" "let mut a = attraction(p, 1.0);"
try Control $m "to_body.scale(gm / (r2 * r2.sqrt()))" "to_body.scale((gm * 1.0001) / (r2 * r2.sqrt()))"
try Control $m "newtonian(relative.into(), along, gm)" "newtonian(p.into(), along, gm)"
try Control $m "third_body::<f64>(p.into(), at.into(), gm)" "third_body::<f64>(p.into(), at.into(), gm * 0.99)"
try Control $m "Triple::from(change.translation + p)" "Triple::from(p)"
try Control $m "field.adjoint(gm, rotation, shifted, along)" "field.adjoint(gm, None, shifted, along)"
try Control $m "inertial_partials(&change, p, v)" "inertial_partials(&FullTransform::IDENTITY, p, v)"
try Control $m "velocity[i] += pull(i + 3)" "velocity[i] += pull(i)"
try Control $m "inertial(&change, p, v), Triple" "inertial(&change, p, Vector3::ZERO), Triple"
try Control $m "self.sum(date, y, 7)" "self.sum(date, y, 0)"
try Control $m "attraction(p - self.position(body, date)?, gm)" "attraction(p, gm)"
try Control $m "attraction(p - at, gm) + attraction(at, gm)" "attraction(p - at, gm)"
try Control $m "change.position(p).into()" "change.rotation.apply(p).into()"
try Control $m "inertial(&change, p, v)
" "inertial(&change, p, Vector3::ZERO)
"
try Control $m "for &term in self.terms {
            let a =" "for &term in self.terms.iter().rev() {
            let a ="
unset CASES
m=src/control/mod.rs
try Control $m "limited = |f: T| if f.value() < most" "limited = |f: T| if f.value() < 0.99 * most"
try Control $m "if f.value() > most { T::constant(most) }" "if f.value() > most { f }"
try Control $m "/ (twice + gain + (gain.square() + twice.square()).sqrt())" "/ (twice + (gain + (gain.square() + twice.square()).sqrt()))"
try Control $m "Push::Full => (m.under(most), T::constant(most))" "Push::Full => (T::constant(most) * m.inverse() * 1.0000000000000002, T::constant(most))"
try Control $m "along.norm() * f / m.square()" "along.norm() * (f / m.square())"
try Control $m "if a.0[0].value().is_nan() { a.0[0] } else { T::ZERO }" "T::ZERO"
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
try Control src/control/jet.rs "{ self.inverse() * c }" "{ let v = self.v.inverse(); self.compose(v * c, -v.square() * c) }"
try Control src/control/jet.rs "- self.v * b.d[i]) * square" "- self.v * b.d[i]) * inverse * inverse"
m=src/control/shooting.rs
try Control $m "iteration == 1 && current.map(f64::to_bits) == state.map(f64::to_bits) { shot" "iteration == 1 { shot.start = current; shot"
try Control $m "for iteration in 1..self.max_iterations" "for iteration in 1..=self.max_iterations"
try Control $m "next.map(|x| 0.0 + x)" "next"
try Control $m "        Ok(y)" "        if y.iter().any(|y| y.v.is_nan()) { Err(Failure::NotANumber(from)) } else { Ok(y) }"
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
try Control $m "multiply(&multiply(&last, &self.matrix), &self.jacobian)" "multiply(&last, &multiply(&self.matrix, &self.jacobian))"
try Control $m "velocity = Vector3::new(x, y, z) + velocity;" "velocity = Vector3::new(x, y, z).scale(0.999) + velocity;"
m=src/bodies/poles.rs
try BodyFrames $m "Self { v: seconds, d: 1.0, dd: 0.0 } * (1.0 / unit)" "Self { v: seconds / unit, d: 1.0 / unit, dd: 0.0 }"
try BodyFrames $m "normalize(pole)], T::root)" "normalize(pole)], T::sqrt)"
try BodyFrames $m "normalize(cross(y, pole))" "normalize(cross(y, normalize(pole)))"
try BodyFrames $m "(E[12], -0.0044)" "(E[12], -0.0043)"
try BodyFrames $m "(d * (d * -1.4e-12).plus(13.17635815))" "(d * 13.17635815)"
try BodyFrames $m "(later - now) / 10.0" "(later - now) * 0.1"
m=src/bodies/frames.rs
try BodyFrames $m "STAY, rotation: quaternion(self.equator::<f64>(center, at))" "STAY, rotation: DualRotation(self.equator::<Dual>(center, at)).now()"
try BodyFrames $m "self.earth_moon_ratio * self.gm(Body::Moon)" "self.gm(Body::EarthMoon) - self.gm(Body::Moon)"
try BodyFrames src/bodies.rs "unit *= scale; v" "unit *= scale * (1.0 + f64::EPSILON); v"
try BodyFrames src/bodies/moon.rs "481267.88088 * tt - 1.3972 * tt" "(481267.88088 - 1.3972) * tt"
try BodyFrames src/frames/transform.rs "[1.0, 2.0, 1.0, 1.0]" "[1.0, 1.0, 1.0, 1.0]"
try BodyFrames src/bodies/sun.rs "Vector3::new(r * c, r * s * ce" "Vector3::new(r * c, r * (s * ce)"
try BodyFrames src/bodies/sun.rs "72.0 * s2" "72.1 * s2"
try BodyFrames src/bodies.rs '"the libration", 1.0,' '"the libration", 1.0 + f64::EPSILON,'
m=src/frames/interpolated.rs
try MovingFrames $m "date.shifted(k as f64 * self.grid.step)" "date.shifted((k as f64 - 1.0) * self.grid.step)"
try MovingFrames $m "if t > goal { break; }" "break;"
try MovingFrames $m "min_by_key(|&k| self.series[k].born)" "max_by_key(|&k| self.series[k].born)"
try MovingFrames $m "low.max(guess.min(high))" "low"
try MovingFrames $m "f.acceleration.scale(0.5)" "f.acceleration"
try MovingFrames $m "(t.shifted(dt), f.shifted(dt))" "(t.shifted(dt), f.shifted(0.0))"
try MovingFrames src/frames/transform.rs "0.5 * dt * dt]" "0.5 * dt.abs() * dt]"
m=src/bodies/frames.rs
try MovingFrames $m "step: JULIAN_DAY / 24.0" "step: 3601.0"
try MovingFrames $m "Interpolating::new(5," "Interpolating::new(6,"
m=src/bodies/poles.rs
try MovingFrames $m "(t * (t * c).plus(b)).plus(a)" "(t * t * c + t * b).plus(a)"
try MovingFrames $m "sum + s * w.sine + c * w.cosine" "sum + (s * w.sine + c * w.cosine)"
try MovingFrames src/ccsds/turn.rs "const SAFE: f64 = 0.999;" "const SAFE: f64 = 0.9999999;"
try MovingFrames src/ccsds/turn.rs "> 1.0e-30" "> 1.0e-32"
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
try Shapes $m "(*to_body != StaticTransform::IDENTITY).then_some(to_body)" "Some(to_body)"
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
try LocalFrames src/ccsds/turn.rs "return [s.atan2(c), angle * sign" "return [s.atan2(c * 1.000000000000001), angle * sign"
try LocalFrames src/magnetic.rs "scale(1.0 / p.norm_sq())" "scale(1.0 / p.norm() / p.norm())"
try LocalFrames src/magnetic.rs "if a == Vector3::ZERO" "if a != Vector3::ZERO"
try LocalFrames src/frames/mod.rs "still(self.gcrf_to_cirf(date, &e, None))" "uniform(self.gcrf_to_cirf(date, &e, None), Vector3::new(1e-12, 0.0, 0.0))"
try LocalFrames $m "Second::vector(v, a, keplerian_jerk(p, v, a))" "Second::vector(v, a, Vector3::ZERO)"
try LocalFrames $m "p.cross(v)], [Vector3::PLUS_I" "p.cross(v).normalize()], [Vector3::PLUS_I"
try LocalFrames src/bodies/frames.rs "BodyAxes::L2(other) => self.libration_step(center, other, true, at)" "BodyAxes::L2(other) => self.libration_step(center, other, false, at)"
try LocalFrames src/magnetic.rs "p.norm() - Ellipsoid::WGS84.radius" "p.norm() - 6378136.6"
try LocalFrames src/ground.rs "velocity: Vector3::ZERO, spin: self.at_rest().spin })" "velocity: Vector3::PLUS_I, spin: self.at_rest().spin })"
m=src/ground.rs
try Shapes src/ellipsoid.rs "l => normalize_angle(l, 0.0)" "l => l"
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
try ThreeBody src/propagation/ode.rs "if next.stop { next.slope = step.rates(te); }" ""
m=src/propagation/free.rs
try FreeMotion src/propagation/ode.rs "if self.whole || since == 0.0 || left == 0.0" "if self.whole"
try FreeMotion $m "to_body.scale(gm / (r2 * r2.sqrt()))" "to_body.scale(gm / r2 / r2.sqrt())"
try FreeMotion $m "to_body.scale(Gradient::variable(6, gm) / (r2 * r2.sqrt()))" "to_body.normalize().scale(Gradient::variable(6, gm) / r2)"
try FreeMotion $m "to_body.normalize().scale(gm / to_body.norm_sq()) + acceleration" "to_body.normalize().scale(gm / to_body.norm_sq())"
try FreeMotion $m "Vector3::combine([2.0, 1.0, 1.0], [rate.cross(v), rate.cross(rate.cross(p)), acceleration.cross(p)])" "Vector3::combine([2.0, 1.0, 1.0], [rate.cross(v), rate.cross(rate.cross(p)), Vector3::ZERO])"
try FreeMotion $m "let (p, v) = (Triple::variables(0, p), Triple::variables(3, v));" "let (p, v) = (Triple::variables(0, p), v.into());"
try FreeMotion $m "along.central(p, mu);" ""
try FreeMotion $m "if mu > 0.0 {" "if mu >= 0.0 && p.x > 0.0 {"
try FreeMotion $m "a.d[0] * velocity.x + a.d[1] * velocity.y + a.d[2] * velocity.z" "a.d[0] * velocity.x + (a.d[1] * velocity.y + a.d[2] * velocity.z)"
try FreeMotion $m "{ 1.0 } else { -0.0 });" "{ 1.0 } else { 0.0 });"
try FreeMotion src/propagation/mod.rs "dot(plane.normal.normalize())" "dot(plane.normal)"
try FreeMotion src/propagation/partials/mod.rs "Source::Sunlight(_) if free => None," ""
try FreeMotion src/propagation/partials/forces.rs "if self.unturned { Rotation::IDENTITY } else { q }" "q"
m=src/propagation/free/shooting.rs
try FreeMotion $m "const MASS: f64 = 1000.0;" "const MASS: f64 = 1000.1;"
try FreeMotion $m "(true, false) => slope / self.time" "(true, false) => slope * (1.0 / self.time)"
try FreeMotion $m "if dated[i + 1] { out[row][date] = 1.0; }" ""
try FreeMotion $m "if key >= count" "if key > count"
try FreeMotion $m "end.y[43 + k] / units[k / 3]" "end.y[43 + k] / units[0]"
try FreeMotion $m "let units = [speed, speed / self.time];" "let units = [speed, self.length / (self.time * self.time)];"
m=src/propagation/free/seen.rs
try FreeManeuver $m "let (place, v) = self.followed(&whole, p, v);" "let (place, v) = self.followed(&self.way::<Transform>(self.frame, self.laws, date, Spin::IDENTITY, &[]), p, v);"
try FreeManeuver $m "{ p } else { change.position(p) };" "{ p } else { place };"
try FreeManeuver $m "down.position(p))), place, v), change.rotation)" "down.rotation.apply(place))), place, v), change.rotation)"
try FreeManeuver $m "return self.constant::<StaticTransform>(*q, date).rotation;" "return self.still(date).rotation.compose(*q, Convention::FrameTransform);"
try FreeManeuver $m "Transform::from(self.constant::<FullTransform>(*q, date)).spin.rotation" "self.constant::<StaticTransform>(*q, date).rotation"
try FreeManeuver $m "let turn = change.spin.rotation;" "let turn = self.still(date).rotation;"
try FreeManeuver $m "self.frame == self.laws && (!matches!(law, Attitude::Nadir(_) | Attitude::Centre(_)) || self.ground == Node::Earth && self.frame == self.gcrf())" "{ let _ = law; true }"
m=src/propagation/maneuvers.rs
try FreeManeuver $m "if !with_rate {" "if !with_rate || true {"
try FreeManeuver $m "&|| earth.turning_to_itrf(false, date).now(), &|| centre]" "&|| earth.gcrf_to_itrf(date, None).rotation, &|| centre]"
try FreeManeuver src/propagation/free.rs "self.others.mass_rate(date, work)]" "0.0]"
try FreeForce src/propagation/free.rs "let outcome = integrate(&mut motion, state, end.since(start), steps, &wanted, |i, y, _| output(i, y));
    if motion.gave_up(&outcome) { return Err(motion.why()); }" "let outcome = integrate(&mut motion, state, end.since(start), steps, &wanted, |i, y, _| output(i, y));"
try FreeManeuver src/propagation/mod.rs "f.stop.is_some()) { event - 1 }" "f.stop.is_some()) { event.max(2) - 2 }"
m=src/forces/light.rs
try FreeForce $m "let sun = s.body(self.ephemeris, Body::Sun);
        let from_sun" "let sun = self.ephemeris.position(Body::Sun, Moment::new(s.date));
        let from_sun"
try FreeForce $m "let sun = s.body(self.ephemeris, Body::Sun);
        let towards" "let sun = self.ephemeris.position(Body::Sun, Moment::new(s.date));
        let towards"
try FreeForce $m "s.seen.is_some() && sun.norm() < 2.0 * SUN_RADIUS" "s.seen.is_some() && sun == Vector3::ZERO"
try FreeForce $m "if s.seen.is_some() && sun == Vector3::ZERO" "if false"
try FreeForce $m "seen_from(&self.frame_from::<T>(all[j].place, s, earth), p)" "seen_from(&to, p)"
try FreeForce src/propagation/free/seen.rs "Some(Node::Body(BodyFrame::new(Center::Moon, BodyAxes::Fixed)))" "Some(Node::Body(BodyFrame::new(Center::Moon, BodyAxes::Icrf)))"
try FreeForce src/forces/empirical.rs "s.turned(law, earth)" "law.rotation(s.p, s.v, || earth)"
try FreeForce src/forces/craft.rs "s.body(ephemeris, *body)" "ephemeris.position(*body, crate::bodies::Moment::new(s.date))"
try FreeForce src/forces/mod.rs "|law| s.turned(law, earth)" "|law| law.rotation(s.p, s.v, || earth)"
m=src/propagation/mod.rs
try FreeForce $m "&mut watching) { w.within(seen, orbits)?; }" "&mut watching) { let _ = (seen, w); }"
try FreeForce $m "s.attitude = if self.seen.is_some() || whole {" "s.attitude = if whole {"
try FreeForce $m "self.free.is_some() { Some((Vector3::combine([1.0, dt, 0.5 * dt * dt]" "self.free.is_some() { Some((Vector3::combine([1.0, 0.0, 0.5 * dt * dt]"
try FreeForce $m "self.left_range |= self.work.inside;" ""
try FreeForce src/propagation/free/seen.rs "(None, (above, StaticTransform { translation: -self.position(body.into(), above, date, earth, &[]), rotation: Rotation::IDENTITY }))" "(Some(Node::Body(BodyFrame::new(body.into(), BodyAxes::Icrf))), none)"
m=src/events/scene.rs
try FreeEvent $m "e.static_transform(a, b, Moment::new(self.date));" "{ let t = e.transform(a, b, Moment::new(self.date)); StaticTransform { translation: t.translation, rotation: t.spin.rotation } };"
try FreeEvent $m "_ => self.place(scene, from, Frame::Gcrf).then(&self.place(scene, Frame::Gcrf, to))," "_ => self.place(scene, Frame::Gcrf, to),"
try FreeEvent $m "e.transform(a, b, Moment::new(self.date)))," "{ let t = e.static_transform(a, b, Moment::new(self.date)); Transform { translation: t.translation, ..still(t.rotation) } }),"
try FreeEvent $m "Frame::Moon if matches!(self.own, Frame::Of(_)) =>" "Frame::Moon if false =>"
try FreeEvent $m "offset: t.translation + s.offset" "offset: s.offset"
try FreeEvent $m "e.transform(frame, BodyFrame::GCRF, Moment::new(self.date)).then(&s)" "{ let t = e.static_transform(frame, BodyFrame::GCRF, Moment::new(self.date)); Transform { translation: t.translation, ..still(t.rotation) } }.then(&s)"
try FreeEvent $m "return e.position_in((*b).into(), frame, Moment::new(self.date));" "return e.static_transform(BodyFrame::GCRF, frame, Moment::new(self.date)).position(e.position(*b, Moment::new(self.date)));"
try FreeEvent $m "let [p, v, _] = e.state_in((*b).into(), frame, Moment::new(self.date)); return (p, v);" "let (p, v) = e.position_velocity(*b, Moment::new(self.date)); return from_gcrf().position_velocity(p, v);"
try FreeEvent $m "Frame::Of(_) => back.compose(self.sky.place(self.scene, Frame::Gcrf, self.own).spin.rotation, Convention::FrameTransform)," "Frame::Of(_) => back,"
try FreeEvent $m "return if self.frozen { seen" "return if false { seen"
try FreeEvent $m "if g.is_nan() && !self.at.p.x.is_nan() { self.fails(Hipparchus::ZeroNorm) } else { g }" "g"
try FreeEvent src/events/watching.rs "if self.orbits { mu } else { f64::NAN }" "3.986004415e14"
m=src/propagation/mod.rs
try FreeEvent $m "        w.go_on();
" ""
try FreeEvent $m "Some(Source::Impulse(m, m.prompted(k)?))" "Some(Source::Impulse(m, m.prompted(k)? * 0))"
m=src/propagation/free/varied.rs
try FreePartials $m "Attitude::Centre(earth) if self.same(law) && !moving" "Attitude::Centre(earth) if false"
try FreePartials $m "|u| q.apply(u + t.translation)" "|u| q.apply(u)"
try FreePartials $m "(p, v - Triple([" "(p, v + Triple(["
try FreePartials $m "first.compose(q, Convention::FrameTransform).compose(*offset, Convention::FrameTransform)" "first.compose(q.compose(*offset, Convention::FrameTransform), Convention::FrameTransform)"
try FreePartials $m "let q = if moving {" "let q = if false {"
try FreePartials $m "p.x == 0.0 && p.y == 0.0 && self.same(law)" "false"
m=src/propagation/partials/forces.rs
try FreePartials $m "self.whole && burn.own" "self.whole"
try FreePartials $m "to_earth, self.whole && burn.own)" "to_earth, false)"
try FreePartials $m "a[0].v.is_nan() && model.ends_inside()" "false"
try FreePartials $m "self.ends(model.dark_varied(s, ground.spin.rotation))" "self.ends(None)"
CASES= one 91 FreePartials src/propagation/faults.rs "Force::Empirical(_) if force.law().is_some() => Some(Orekit::UndefinedOrbit.into())," ""
m=src/propagation/partials/mod.rs
try FreePartials $m "+ watching + plane;" "+ watching;"
try FreePartials src/propagation/free/shooting.rs "if let Some(why) = patches.iter().enumerate().find_map(" "if let Some(why) = patches.iter().enumerate().take(0).find_map("
try FreeForce src/propagation/ode.rs "if ddy.is_nan() { return ddy; }" ""
try FreePartials $m "v: if free { v } else {" "v: if false { v } else {"
try FreePartials $m "Source::Sunlight(_) if free => None," ""
try FreePartials $m "Some(f) => f.derivative_along(date, &y" "Some(_) => forces.derivative_along(date, &y"
try FreePartials src/propagation/maneuvers.rs "burn.own && work.with_rate" "false"
try FreePartials src/propagation/free.rs "!(rates && matches!(law, Attitude::Nadir(_)))" "(true || rates)"
try FreePartials src/bodies/frames.rs "Transform { translation: -p, velocity: -v, ..Transform::IDENTITY } };
        between(BodyFrame { center: center.parent()" "Transform { translation: -p, ..Transform::IDENTITY } };
        between(BodyFrame { center: center.parent()"
# Each shooting arc gets the same forces as in propagation.
unset CASES
m=src/ffi/free.rs
try FreePartials $m "shared[i].forces(&jobs[i], maneuvers[i].first())" "shared[i].forces(&jobs[i], None)"
try FreePartials $m "more: more[i].first().map(|o| &o.more), ..shared[i]" "more: None, ..shared[i]"
CASES="0 shooting"
try FreeMotion src/propagation/partials/mod.rs "y[3..6].iter().any(|v| v.is_infinite())" "false"
try FreeMotion $m "shared[i].forces(&jobs[i], maneuvers[i].first())" "shared[i].forces(&jobs[i], None)"
try FreeMotion $m "more: more[i].first().map(|o| &o.more), ..shared[i]" "more: None, ..shared[i]"
for force in gravity sunlight drag tides bodies; do
  try FreeMotion $m "more: more[i].first().map(|o| &o.more), ..shared[i]" "$force: None, more: more[i].first().map(|o| &o.more), ..shared[i]"
done
try FreeMotion $m "more: more[i].first().map(|o| &o.more), ..shared[i]" "relativity: false, more: more[i].first().map(|o| &o.more), ..shared[i]"
try FreeMotion $m "shared[i].forces(&jobs[i]" "shared[0].forces(&jobs[i]"
try FreeMotion $m "shared[i].forces(&jobs[i]" "shared[i].forces(&jobs[0]"
try FreeMotion $m "motion, steps: Steps { min: set.min_step, max: set.max_step, absolute: job.absolute" "motion, steps: Steps { min: set.min_step, max: set.max_step, absolute: jobs[0].absolute"
try FreeMotion $m "motion, steps: Steps { min: set.min_step, max: set.max_step, absolute: job.absolute" "motion, steps: Steps { min: set.min_step, max: set.max_step * 0.1, absolute: job.absolute"
try FreeMotion $m "fixed_dates: &dates, wanted: &wanted" "fixed_dates: &[], wanted: &wanted"
try FreeMotion $m "fixed: &fixed, fixed_dates: &dates" "fixed: &[], fixed_dates: &dates"
try FreeMotion $m "wanted: &wanted, length: units[0]" "wanted: &[], length: units[0]"
try FreeMotion $m "iterations: iterations.max(0) as u32" "iterations: iterations.max(1) as u32"
m=src/propagation/free/varied.rs
try FreeMotion $m "facing(state, Target::Centre(shape).state(state, spin)?)?;" ""
try FreeMotion $m "FieldTurn::aligning([sight.normalized(), normal], axes, 1.0e-6).map(drop)" "{ let _ = (normal, axes); Ok(()) }"
unset CASES
m=src/forces/partials/light.rs
try FreePartials $m "if !seen.within(own) { return None; }" "if seen.within(own) { return None; }"
try FreePartials $m "if x.at.seen.is_some() && lit.v.is_nan() { return Triple([lit; 3]); }" ""
try FreePartials $m "if around_sun(x.at, sun) {" "if false {"
try FreePartials src/forces/light.rs "if T::VARIES { return Transform::IDENTITY; }" ""
try FreePartials src/forces/partials/craft.rs "x.at.body(ephemeris, *body)" "ephemeris.position(*body, crate::bodies::Moment::new(x.at.date))"
try FreePartials src/forces/partials/mod.rs "|law| pointing::turning(law, x.at, earth, false)" "|law| pointing::attitude(law, x.at.p, x.at.v, earth, false)"
m=src/tides/solid.rs
try OtherTides $m "if self.conventions == Conventions::Iers1996 { &SOLID_1996 } else { &SOLID }" "&SOLID"
try OtherTides $m "const FACTOR: f64 = -1.348e-9 / ARC_SECOND;" ""
try OtherTides $m "FACTOR * (0.0112 * e.x - e.y)]" "0.0112 * FACTOR * e.x - FACTOR * e.y]"
try OtherTides $m "[FACTOR * (m1 - 0.0115 * m2), FACTOR * (m2 + 0.0115 * m1)]" "[FACTOR * (m1 + 0.0115 * m2), FACTOR * (m2 - 0.0115 * m1)]"
try OtherTides $m "if date <= of(&ANNUAL_POLE[0])" "if date < of(&ANNUAL_POLE[0])"
try OtherTides $m "if date > of(&ANNUAL_POLE[ANNUAL_POLE.len() - 1])" "if date >= of(&ANNUAL_POLE[ANNUAL_POLE.len() - 1])"
try OtherTides $m "partition_point(|p| of(p) <= date) - 1).min" "partition_point(|p| of(p) <= date) - 1).max(1).min"
try OtherTides $m "t * (0.00083 * ARC_SECOND / JULIAN_YEAR)" "t / JULIAN_YEAR * (0.00083 * ARC_SECOND)"
try OtherTides $m "for m in 2..self.love.size {" "for m in 2..4 {"
try OtherTides $m "let ratio = self.field.ae / r;" "let ratio = 1.0 / (r / self.field.ae);"
m=src/tides/mod.rs
try OtherTides $m "None => ephemeris.position_in(center, BodyFrame::GCRF, moment)," "None => Vector3::PLUS_I,"
try OtherTides $m "solid.filter(|c| *c != ocean.conventions).map(|_| arguments(ocean.conventions))" "None"
try OtherTides $m "other => Arguments::sidereal(other, date" "_ => Arguments::sidereal(Conventions::Iers2003, date"
try OtherTides src/tides/ocean.rs "pole && conventions == Conventions::Iers2010" "pole"
m=src/propagation/free.rs
try OtherTides $m "tides.update_in(*frame, date, &mut work.tides_there);" "tides.update_in(BodyFrame::GCRF, date, &mut work.tides_there);"
try OtherTides $m "there.rotation, there.translation + p, &mut work.gravity" "there.rotation, p, &mut work.gravity"
m=src/events/ellipse.rs
try Geometry $m "(1.0 - c * c).sqrt()" "sin_cos(acos(c)).0"
try Geometry $m "if along_x >= along_y" "if along_x > along_y"
try Geometry $m "if crude > far { return crude; }" ""
try Geometry $m "if side.abs() < 1.0e-12 {" "if side.abs() < 1.0e-14 {"
try Geometry $m "self.at(if sight.dot(self.major) > 0.0 { 0.0 } else { PI })" "self.at(if sight.dot(self.axes[0]) > 0.0 { 0.0 } else { PI })"
try Geometry $m "-2.0 * f0 * f1 / (2.0 * f1 * f1 - f0 * f2)" "-f0 / f1"
try Geometry $m "if dx * f0 > 0.0 { dx = -1.5 * f2 / f1; }" ""
try Geometry $m "if dx.abs() < 1.0e-12 { break; }" "if dx.abs() < 1.0e-6 { break; }"
try Geometry $m "body.crossing(line.origin, line.direction, from)" "body.crossing(from, towards - from, from)"
try Geometry $m "met || matches!" "matches!"
try Geometry $m "f64::from(-i) * step" "f64::from(n - i) * step"
try Geometry $m "if limb.is_inside(from) {" "if false {"
try Geometry src/math/third.rs "3.0 * f[2] * x * y" "2.0 * f[2] * x * y"
m=src/math/sphere/cap.rs
try Geometry $m "p.distance(self.center) <= self.radius + tolerance" "p.distance(self.center) <= self.radius"
try Geometry $m "extreme.truncate(ball.support.len());" ""
try Geometry $m "if d > best.1 { (*p, d) }" "if d >= best.1 { (*p, d) }"
try Geometry $m "points[0] = p;" "points[0] = points[i];"
try Geometry $m "if h < self.tolerance() {" "if false {"
try Geometry $m "(1.0 + h * h - r * r) / (2.0 * h)" "0.5 * (h + (1.0 - r * r) / h)"
try Geometry src/math/exact.rs "let shift = (bits(d) - 64).max(0);" "let shift = (bits(d) - 53).max(0);"
m=src/math/sphere/boundary.rs
try Geometry $m "let Some(cut) = &node.cut else { return };" "let node = &super::tree::Node { plus: node.minus, minus: node.plus, ..node.clone() };
        let Some(cut) = &node.cut else { return };"
try Geometry $m "if offset.abs() < closest.offset {" "if true {"
try Geometry src/math/sphere/arcs.rs "(x - y).abs() <= tolerance" "x == *y"
m=src/geoid.rs
try Geometry $m "let b = a * (1.0 - self.shape.flattening);" "let b = self.polar_radius();"
try Magnetic $m "p.altitude - self.undulation(p.latitude, p.longitude, work)" "p.altitude - self.undulation(p.latitude + 1e-9, p.longitude, work)"
try Magnetic $m "Line::along(line.origin, line.direction)" "Line::through(line.at(0.0), line.at(1.0e6))"
try Magnetic $m "let square = |radius: f64| radius * radius - d2;" "let square = |radius: f64| radius * radius - line.origin.norm_sq() * (1.0 + 4e-16);"
try Magnetic $m "high.sqrt(), 1.0e-6, 100)?" "high.sqrt(), 1.0e-3, 100)?"
m=src/tessellation/aiming.rs
try Tessellation $m "Self::Own(own) => own.singular.clone" "Self::Own(_) => POLES.clone"
try Tessellation $m "zone.cap()?.center.opposite()" "zone.cap()?.center"
try Tessellation src/events/scene.rs "orbit.with_mean().shifted" "orbit.shifted"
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
        Ok((k, [p, v]))" "Ok((k, [p, v]))"
m=src/orbits/smooth.rs
try Interpolation $m "1.0 / (3.0 * c * c)" "1.0 / (3.0 * (c * c))"
try Interpolation $m "- (ex * s - ey * c)," "- ex * s + ey * c,"
try Interpolation $m "self.compose(fast::sinh(self.v), fast::cosh(self.v))" "self.compose(fast::sinh(self.v), fast::cosh(self.v) * (1.0 + f64::EPSILON))"
try Interpolation $m "open + (ex * c + ey * s) }" "open + ex * c + ey * s }"
try Interpolation $m "f0 * f12" "f12 * (f0 * (1.0 + f64::EPSILON))"
try Interpolation $m "e1.value() + x.value() * x.value() / 6.0 >= 0.1" "e1.value() + x.value() * x.value() / 6.0 >= 0.4"
m=src/orbits/orbit.rs
try Interpolation $m "pow(r2, 1.5)" "r2.sqrt() * r2"
try Interpolation $m "let tolerance = mu * 1e-9;" "let tolerance = mu * 1e-7;"
try Interpolation $m ".abs() > 1e-15" ".abs() > 1e-8"
try Interpolation $m "return n * (1.0 / (1.0 - y[1] * c - y[2] * s));" "return n / (1.0 - y[1] * c - y[2] * s);"
try Interpolation $m "if h == 0.0 { sin_cos(values[4]) } else { (q[4] / h, q[3] / h) }" "sin_cos(values[4])"
try Interpolation $m "return Self::with_rates(self.variables, self.values, self.rates, mu);" "return Some(*self);"
try Interpolation $m "return Self::with_rates(self.variables, self.values, self.rates, mu);" "return Some(Self::accept(self.variables, self.values, self.rates, mu));"
try Interpolation $m "t == TimeOffset::ZERO" "t.to_f64() == 0.0"
try Interpolation $m "&& values[0] < 0.0 && x.v.is_nan()" "&& false"
try Interpolation src/orbits/smooth.rs "if l.size() == 0.0" "if l.value() == 0.0"
try Interpolation $m "if self.forced { self.angle(Anomaly::True)? }" "if self.forced { self.angle(Anomaly::True).unwrap_or_default() }"
try Interpolation $m "extra + ahead.position.scale(-mu / (r2 * r2.sqrt()))" "extra + p.scale(-mu / (r2 * r2.sqrt()))"
try Interpolation $m "let ahead = self.kepler_shifted(dt)?.with_kind_of(self)?;" "let mut ahead = self.kepler_shifted(dt)?; if dt < 0.0 { ahead = ahead.with_kind_of(self)?; }"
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
try Interpolation $m "-2.0 * inv * d[0]" "-inv * d[0]"
m=src/covariance/interpolation.rs
try Interpolation $m "a[i][j] * (1.0 - w) + b[i][j] * w" "a[i][j] + (b[i][j] - a[i][j]) * w"
try Interpolation $m "(k - i) / (i + 1)" "(k - i) * c / (i + 1) / c.max(1)"
try Interpolation $m "4.0 * x - 2.0 * x * x - 1.0" "1.0 - 2.0 * (1.0 - x) * (1.0 - x)"
try Interpolation $m "(5, 5) => 2.0 * c[0][5] * m" "(5, 5) => c[0][5] * m"
try Interpolation $m "2.0 * c[0][0] * m * m * 0.5" "2.0 * c[0][0] * m * m"
try Interpolation $m "Nodes { threshold: self.nodes.threshold, ..self.orbit }" "self.orbit"
m=src/covariance/mapper.rs
try Interpolation $m "axes: Axes::Qsw, inertial: false" "axes: Axes::Tnw, inertial: false"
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
try Stored $m "if date <= self.date && !self.before { return Ok(*orbit); }" ""
try Stored $m "ex * s + ey * c, hx * cn" "ex * s - ey * c, hx * cn"
try Stored $m "date <= effect.date && !effect.before { s.mass_rate }" "effect.before { s.mass_rate }"
m=src/propagation/ode.rs
try Stored $m "if side(low) <= 0 { return Some(low); }" "if side(low) < 0 { return Some(low); }"
try Stored $m "if side(high) >= 0 { return Some(high); }" "if side(high) > 0 { return Some(high); }"
try Stored $m "x.round_ties_even() as usize" "half"
try Stored $m "let mut i = near;" "let mut i = self.pieces.len() - 1;"
try Stored $m "let before = |x: f64, y: f64| if forward { x < y } else { x > y };" "let before = |x: f64, y: f64| x < y;"
try Stored $m "(from, to, self.steps.len())" "(from, step.t1, self.steps.len())"
m=src/propagation/mod.rs
# this looks for a sign among zeros for hours
JAVA_LIMIT=120 try NumericalEvent $m "if self.left_range { return f64::NAN; }" ""
try Stored $m "r.event(event.t);" ""
try Stored $m "r.cut();" ""
m=src/orbits/orbit.rs
try Stored $m "memory: Some((part(self.values), part(self.rates), kind))" "memory: None"
try Stored $m "if is_fall(p, v) { return Err(Hipparchus::ZeroNorm.into()); }" ""
m=src/analytical/glonass.rs
try Almanac $m "let flattening = 1.0 / (a * (-(e * e) + 1.0) * (1.0 / RADIUS));" "let flattening = RADIUS / (a * (-(e * e) + 1.0));"
try Almanac $m "1.0 / (period * (1.0 / (2.0 * ICD_PI)))" "(2.0 * ICD_PI) / period"
try Almanac $m "const ICD_PI: f64 = 3.14159265358979;" "const ICD_PI: f64 = PI;"
try Almanac $m "(t.v * (1.0 / mean_period)).floor()" "(t.v * (1.0 / mean_period)).trunc()"
try Almanac $m "plus(-(orbit * orbit * self.period_rate))" "plus(0.0)"
try Almanac $m "else if l.v == e.v { Second::constant(0.5 * ICD_PI) }" "else if l.v == e.v && h.v == 0.0 { Second::ZERO }"
try Almanac $m "if self.start == 27 { 1460 } else { 1461 }" "1461"
try Almanac $m "cycle as f32 + 0.5)" "cycle as f32 + 0.49)"
try Almanac $m "if (a - last).abs() <= 0.01" "if (a - last).abs() <= 0.001"
try Almanac $m "        f64::NAN
    }" "        last
    }"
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
try Almanac $m "Some(orbit.semi_major_axis())" "None"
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
try Conversion src/orbits/orbit.rs "self.jacobian(self.variables.with_angle(Anomaly::True))?" "self.jacobian(self.variables)?"
try Conversion $m "relative: [self.tolerance / orbit.position.norm(); 7]" "relative: [0.0; 7]"
try Conversion $m "map_or(field.mu, Driver::value)" "map_or(self.orbit.mu, Driver::value)"
try Conversion $m "|y| (wanted, dsst" "|y| (given, dsst"
try Conversion $m "AFTER: f64 = 10.0" "AFTER: f64 = 1.0"
try Conversion $m "1.0 / (1u64 << 20) as f64" "1.0 / (1u64 << 21) as f64"
try Conversion $m "normalize_angle(values[i], PI)" "normalize_angle(values[i], 0.0)"
m=src/conversion/parameters.rs
try Conversion $m "const M2_SCALE: f64 = 1.0 / ATTRACTION;" "const M2_SCALE: f64 = 2.0 / ATTRACTION;"
m=src/conversion/least_squares.rs
try Conversion src/analytical/partials/mod.rs "Self(self.0 * b.0.inverse())" "Self(self.0 / b.0)"
try Conversion src/analytical/partials/brouwer_lyddane.rs "let over = |x: T, y: T| x * y.inverse();" "let over = |x: T, y: T| x / y;"
try Conversion src/analytical/partials/eckstein_hechler.rs "+ cx * (mean.ey - eps2)).shift(eps2)" "+ cx * mean.ey)"
try Conversion src/analytical/partials/eckstein_hechler.rs "s4 * 52.5" "s4 * 52.0"
try Conversion src/analytical/partials/eckstein_hechler.rs "xs4 - yc4], self.ey) + y" "xs4], self.ey) - yc4 * self.ey[4] + y"
try Conversion src/analytical/partials/brouwer_lyddane.rs "e34 * fs14 * cc * 0.3125" "e34 * fs14 * (cc * 0.3125)"
try LeastSquaresMean $m "Theory::Sgp4(_) => MU," "Theory::Sgp4(_) => osculating.mu,"
try LeastSquaresMean $m "perigee + node + mean.angle(kind)" "perigee + (node + mean.angle(kind))"
try LeastSquaresMean $m "averaged.get_or_insert_with(first)" "averaged.insert(first())"
m=src/dsst/osculating.rs
try LeastSquaresMean $m "Auxiliary { e, ..Auxiliary::new([a, ex, ey, hx, hy, l]) }" "Auxiliary::new([a, ex, ey, hx, hy, l])"
try LeastSquaresMean $m "smooth::argument(Origin::Longitude, Anomaly::True, true_, ex, ey, Anomaly::Mean)?" "l"
try LeastSquaresMean $m "longitude: all[5], date, mass, parameters: &[] }, true_)" "longitude: l, date, mass, parameters: &[] }, true_)"
m=src/tle/changing.rs
try LeastSquaresMean $m "134.0 / 81.0" "135.0 / 81.0"
try LeastSquaresMean $m "* delta).plus(1.0 / 3.0)" "* delta).plus(0.3333333)"
try LeastSquaresMean $m ">= 1.0 / 6.4" ">= 1.0 / 5.0"
try LeastSquaresMean $m "if e.v < 1e-6 {" "if false {"
try LeastSquaresMean $m "s.em.v >= 0.5" "s.em.v >= 0.6"
try LeastSquaresMean $m "n.v < 0.0052359877" "n.v < 0.0043"
try LeastSquaresMean $m "+ to + -perigee" "+ (to - perigee)"
try LeastSquaresMean src/tle/partials/deep.rs "* (2.0 * ze)" "* ze"
try LeastSquaresMean src/tle/partials/deep.rs "sinzf * coszf * -0.5" "sinzf * coszf * 0.5"
try LeastSquaresMean src/tle/partials/deep.rs "self.xinc.value().abs() >= 0.2" "self.xinc.value().abs() >= 0.02"
try LeastSquaresMean src/tle/partials/deep.rs "-self.xnode * sinis * pinc" "-self.xnode * (sinis * pinc)"
try LeastSquaresMean src/tle/partials/deep.rs "let a7 = -sinh * b.cosg + cosh * b.cosi * b.sing;" "let a7 = -sinh * b.cosg + cosh * (b.cosi * b.sing);"
try LeastSquaresMean src/tle/partials/deep.rs "a1 * -6.0 * a5" "a1 * a5 * -6.0"
try LeastSquaresMean src/tle/partials/deep.rs "z2 + z2 + beta02 * z32" "z2 + (z2 + beta02 * z32)"
try LeastSquaresMean src/tle/partials/deep.rs "plus(-21.0)" "plus(-20.0)"
try LeastSquaresMean src/tle/partials/deep.rs "s4 * b.ze * -18.0" "s4 * (b.ze * -18.0)"
try LeastSquaresMean src/tle/partials/mod.rs "for j in 0..10 {" "for j in 0..4 {"
try LeastSquaresMean src/tle/partials/mod.rs "if j == 0 && first.value() > limit.value() { limit } else" "if false { limit } else"
try LeastSquaresMean src/tle/partials/mod.rs "(fdot + esin * 0.5 * first)" "fdot"
try LeastSquaresMean src/tle/partials/mod.rs "xn * temp1 * x1mth2 * sin2u" "xn * (temp1 * x1mth2) * sin2u"
try LeastSquaresMean src/tle/partials/mod.rs "rk * (1000.0 * EARTH_RADIUS)" "rk * 1000.0 * EARTH_RADIUS"
m=src/waypoints.rs
try Utilities $m "Ok(i) => sorted[i].1 = p.1," "Ok(_) => {}"
try Utilities $m "Station::at(earth, &point)" "Station::new(earth, point.latitude, point.longitude, point.altitude)"
try Utilities $m "earth.position(&next) - p" "earth.position(&Geodetic::normalized(next.latitude, next.longitude, next.altitude)) - p"
try Utilities $m "self.waits_after || date == last.0" "self.waits_after"
try Utilities $m "if date < first.0" "if date <= first.0"
try Utilities $m "let x = pole.orthogonal();" "let x = pole.normalize().orthogonal();"
try Utilities $m "(d + 1.0) * climb" "d * climb"
m=src/ellipsoid/loxodrome.rs
try Utilities $m "cos(self.azimuth);" "sin(FRAC_PI_2 - self.azimuth);"
try Utilities $m ".clamp(-FRAC_PI_2, FRAC_PI_2)" ".clamp(-4.0, FRAC_PI_2)"
try Utilities $m "const THRESHOLD: f64 = 1e-6;" "const THRESHOLD: f64 = 1e-7;"
try Utilities $m "distance.abs() < 1e-9 { return self.start; }" "distance.abs() < 1e-9 { return Geodetic { altitude: self.altitude, ..self.start }; }"
try Utilities $m "log(tan(PI / 4.0 + latitude / 2.0)) + (e / 2.0) * log((1.0 - s) / (1.0 + s))" "log(tan(PI / 4.0 + latitude / 2.0)) + (e / 2.0) * (log(1.0 - s) - log(1.0 + s))"
m=src/trend.rs
try Utilities $m "o.weight.sqrt()" "o.weight"
try Utilities $m "<= rms;" "<= 0.0;"
try Utilities $m "columns.extend([c, s]);" "columns.extend([s, c]);"
try Utilities $m "-w * w * (k[0] * c + k[1] * s)" "-w * (w * (k[0] * c + k[1] * s))"
try Utilities $m "take_while(|d| *d < end)" "take_while(|d| *d <= end.shifted(step))"
try Utilities $m "* k[i] * power; power *= t; }
        for (w" "* (k[i] * power); power *= t; }
        for (w"
m=src/math/taylor.rs
try Utilities $m "ratio * ee - 2.0 * (first * e)" "ratio * ee - 2.0 * first * e * (1.0 + f64::EPSILON)"
try Utilities $m "v * w + 0.0, v * e + d * w + 0.0" "v * w, v * e + d * w"
try Utilities $m "total.0[0] = linear_combination(a.map(|a| a.0[0]), b.map(|b| b.0[0]));" ""
try Utilities $m "0.6 * Self::norm(u)" "0.7 * Self::norm(u)"
m=src/ccsds/turn.rs
try Utilities $m "dd.map(|c| 2.0 * c)" "dd"
try Utilities $m "change.axis(Convention::VectorOperator)" "change.axis(Convention::FrameTransform)"
try Utilities $m "(2.0e-15 - 1.0) * size" "-size"
try Utilities $m "0.5 * acceleration * dt * dt" "0.5 * acceleration * (dt * dt)"
n=src/propagation/normalization.rs
try Utilities $n "square /= ((n - m + 1) * (n + m)) as f64;" "square /= (n - m + 1) as f64; square /= (n + m) as f64;"
try Utilities $n "if factor < f64::MIN_POSITIVE { return Err(Error::new(Orekit::GravityFieldNormalizationUnderflow, [n.into(), m.into()])); }" ""
n=src/propagation/icgem/formats.rs
try GravityFile src/propagation/icgem.rs "{ let f = of(i); *cs = cs.map(|x| x * f); }" "{ let f = 1.0 / of(i); *cs = cs.map(|x| x / f); }"
try GravityFile src/propagation/icgem.rs "scale(1.0 / JULIAN_YEAR, factor(i))" "scale(1.0, factor(i)) / JULIAN_YEAR"
try GravityFile $n "plain: !line.contains(" "plain: line.contains("
m=src/units.rs
try Units $m "Fraction(1, 2) => t.scale.sqrt()" "Fraction(1, 2) => fast::pow(t.scale, 0.5)"
try Units $m "scale: 1.0 / t.scale" "scale: t.scale"
try Units $m "3 => fast::cbrt(s)" "3 => fast::pow(s, 1.0 / 3.0)"
try Units $m "factor: from.1.scale / to.1.scale" "factor: from.1.scale * (1.0 / to.1.scale)"
try Units $m "'\\u{a0}' | " ""
m=src/time/leaps.rs
try TimeFiles $m 'if values[3] == NONE { from } else { values[3] }' 'values[3]'
try TimeFiles $m "take_while(|j| **j <= first)" "take_while(|j| **j < first)"
try TimeFiles $m "(b.1 - a.1).abs() > 0.5" "(b.1 - a.1) > 0.5"
try TimeFiles $m 'julian.ceil()' 'julian.floor()'
m=src/time/codes.rs
try TimeFiles $m "b as i64 * n / d" "b as i64 * (n / d)"
try TimeFiles $m "(time.seconds / 60).min(1439)" "(time.seconds / 60)"
try TimeFiles $m "number(&time[2..4]) as i32)" "number(&time[2..4]) as i32 + 1)"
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
try GnssFiles $m "(Some(end), Some(until)) => until > end," "(Some(end), Some(until)) => until >= self.start.unwrap_or(end),"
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
try GnssFiles $m "sorted.dedup_by_key(|f| f.0);" ""
try GnssFiles $m "sorted.dedup_by_key(|f| f.0);" "sorted.reverse(); sorted.dedup_by_key(|f| f.0); sorted.reverse();"
try GnssFiles $m "if step.is_nan() || step <= SAME_DATE { self.lines.pop(); }" "if step.is_nan() || step.abs() <= SAME_DATE { self.lines.pop(); }"
try GnssFiles $m "1 + satellites.contains(name) as usize" "1"
try GnssFiles $m 'self.order[start..].sort_by_key(|&i| self.lines[i as usize].date.chronological());' ''
m=src/data.rs
try Data $m "a.0.encode_utf16().cmp(b.0.encode_utf16())" "a.0.cmp(&b.0)"
try Data $m 'Ok(true) => return Ok(()),' 'Ok(true) => {}'
try Data $m "[EopFormat::Finals, EopFormat::Xml, EopFormat::C04, EopFormat::BulletinB, EopFormat::BulletinA, EopFormat::Csv]" "[EopFormat::Finals, EopFormat::Xml, EopFormat::C04, EopFormat::BulletinB, EopFormat::BulletinA]"
try Data $m ", 5.0 * JULIAN_DAY, how)" ", 6.0 * JULIAN_DAY, how)"
try Data $m "{ \"finals2000A.\" }" "{ \"finals.\" }"
m=src/inflate.rs
try Data $m "(258, 0)]" "(257, 0)]"
try Data $m "bits.held >>= bits.count % 8;" ""
try Data $m "|| packed == u32::MAX)" ")"
try Data $m "let n = if fits(4) { 4 } else { 8 };" "let n = 4;"
m=src/frames/eop_files.rs
try Data $m "Date { month: 12, day: 31, ..Date::from_mjd(mjd) }.mjd()" "mjd"
try Data src/frames/eop_c04.rs "return Some(Err(how.wrong(Error::new(Orekit::InconsistentDatesInIersFile, [Part::File, date.year.into(), date.month.into(), date.day.into(), day.into()])))); }
        let hour = if rates { whole(3).and_then(|hour| DateTime::check_time(hour, 0, TimeOffset::ZERO).map(|()| hour)) } else { Ok(0) };
        let hour = match hour { Ok(hour) => hour, Err(e) => return Some(Err(how.stop(e)))" "return None"

m=src/troposphere/delays.rs
try DelayPartials $m "lift((t.inverse() * 0.371800 - 12.96e-6) / t)" "lift((T::from(0.371800) / t - 12.96e-6) / t * 1.0000000000000002)"
try DelayPartials $m "a2 * a2 + a2 * 12.0 * b" "a2 * a2 + b * 12.0 * a2"
try DelayPartials $m "b * tan * tan * l0" "b * (tan * tan) * l0"
try DelayPartials src/troposphere/weather.rs "(-(dh * 2.26e-5) + 1.0).pow(5.225)" "(-(dh * 2.26e-5) + 1.0).power(T::from(5.225))"
m=src/troposphere/source.rs
try DelayPartials $m "w * G::constant(self.delay - dry)" "w * G::constant(self.delay) - w * G::constant(dry)"
try DelayPartials $m "h.v * 0.0 + w.v" "w.v"
try DelayPartials $m "let wet = self.delay - dry;
        let [h, w] = self.factors.at(a, elevation);" "let wet = self.delay;
        let [h, w] = self.factors.at(a, elevation);"
try DelayPartials $m "h + dry + (w + wet)" "h + w + (dry + wet)"
try DelayPartials $m "Ok(air.field_at(a)?.field_zenith_delay())" "Ok(air.field_at(a)?.field_zenith_delay().map(|x| x * 1.0000000000000002))"
try DelayPartials $m "itu.field_weather(a.utc, &a.date, &a.point)" "Weather::fixed(&itu.weather(a.utc, a.date.date, &Geodetic { latitude: a.point.latitude.value(), longitude: a.point.longitude.value(), altitude: a.point.altitude.value() }))"
try DelayPartials $m "map_or([UNKNOWN; 4], |g| g.map(|x| x.v))" "map_or([UNKNOWN; 4], |g| g.map(|x| x.v * 1.0000000000000002))"
try DelayPartials $m "&a.date, &a.point)?.coefficients() }" "&a.date, &a.point)?.coefficients().map(|a| a * 1.0000000000000002) }"
try DelayPartials $m "grid.has_gradients().then(|| of_grid(grid))" "Some(of_grid(grid))"
try DelayPartials $m "Self::One => [1.0; 2]" "Self::One => [1.0, 1.0 + 1e-15]"
try DelayPartials $m "pressure_delay(a.point.altitude, w)" "pressure_delay(w.altitude, w)"
m=src/troposphere/delays.rs
try DelayPartials $m "Scalar::sin(elevation) * elevation.tan() + 0.0032" "Scalar::sin(elevation) * elevation.tan() + 0.0031"
try DelayPartials $m "[f * (nh * c + eh * s), f * (nw * c + ew * s)]
}

/// The hydrostatic" "[f * nh * c + f * eh * s, f * (nw * c + ew * s)]
}

/// The hydrostatic"
try DelayPartials $m "w.pressure / 100.0 * 77.64e-6 / t)" "w.pressure / t / 100.0 * 77.64e-6)"
m=src/troposphere/weather.rs
try DelayPartials $m "let rh = self.vapor / humidity.field_vapor(self.pressure, self.temperature, T::ONE)?;" "let rh = (humidity.field_vapor(self.pressure, self.temperature, T::ONE)? / self.vapor).inverse();"
try DelayPartials $m "33.93711047 + t.inverse() * -6343.1645" "33.93711047 + T::from(-6343.1645 / t.value())"
try DelayPartials $m "self.mean_temperature.inverse() * 377600.0" "T::from(377600.0 / self.mean_temperature.value())"
m=src/troposphere/itu.rs
try DelayPartials $m "(-(altitude * LAPSE) + (1.0 - turning(latitude)))" "(-(altitude * LAPSE) + 1.0 - turning(latitude))"
try DelayPartials $m "let ratio = (decrease + 1.0) * surface / DRY;
    let alpha = (ratio" "let ratio = (decrease + 1.0) * (surface / DRY);
    let alpha = (ratio"
try DelayPartials $m "(high / pressure).power(decrease + 1.0)" "(high / pressure).pow(decrease.value() + 1.0)"
try DelayPartials $m "(day * (TWO_PI / 365.25)).sin_cos()" "(day * TWO_PI / 365.25).sin_cos()"
try DelayPartials $m "w.mean_temperature * (w.decrease + 1.0) * g * DRY_MASS" "g * DRY_MASS * (w.decrease + 1.0) * w.mean_temperature"
m=src/troposphere/gpt.rs
try DelayPartials $m "self.since_start(utc, date.date)) * (2.0 * PI / JULIAN_YEAR)" "self.since_start(utc, date.date)) / JULIAN_YEAR * 2.0 * PI"
try DelayPartials $m "c1 * m[1] + s1 * m[2] + c2 * m[3] + s2 * m[4] + m[0]" "m[0] + c1 * m[1] + s1 * m[2] + c2 * m[3] + s2 * m[4]"
try DelayPartials $m "-height * (9.80665 * 28.965e-3 / 8.3143) / (temperature" "-height * 9.80665 * 28.965e-3 / 8.3143 / (temperature"
try DelayPartials $m "* (self.pressure * self.humidity / (self.humidity * 0.378 + 0.622))" "* self.pressure * (self.humidity / (self.humidity * 0.378 + 0.622))"
m=src/troposphere/tabulated.rs
try DelayPartials $m "{ -e + U::from(PI) }" "{ U::from(PI - e.value()) }"
try DelayPartials $m "(ratio * 3.0 - (d[i] + d[i])" "((y[i + 1] - y[i]) * 3.0 / number(w) - (d[i] + d[i])"
try DelayPartials src/troposphere/source.rs "table.field_zenith(a.point.altitude).and_then(|_| table.field_slant(a.point.altitude, elevation, constant))" "table.field_slant(a.point.altitude, elevation, constant)"
m=src/ionosphere/nequick/partials.rs
try DelayPartials $m "(a * e + b) / (e + 1.0)" "b + (a - b) * (e / (e + 1.0))"
try DelayPartials $m "amplitude * e / (one * one)" "amplitude * (e / (one * one))"
try DelayPartials $m "&day.turns, low.nth(k), high.nth(k))" "&day.turns, if k == 0 { low.nth(k) } else { 0.0 }, high.nth(k))"
try DelayPartials $m "(1..T::COUNT).any(|k| high.nth(k) != 0.0)" "false"
try DelayPartials src/geodetic.rs "        longitude.v += PI;" ""
try DelayPartials $m "T::plus_product, &F2," "|sum, a, b| { let p = a.product(b); let mut r = sum + p; for k in 1..T::COUNT { r.set_nth(k, sum.nth(k) + a.nth(k) * b.nth(0) + a.nth(0) * b.nth(k)); } r }, &F2,"
try DelayPartials $m "b1_bottom.at_least(7.0)" "b1_bottom.at_least(25.0)"
try DelayPartials $m "if fo_f1.value() < 0.5 {" "if fo_f1.value() < 0.4 {"
try DelayPartials $m "if galileo { h.at_least(100.0) }" "if false { h.at_least(100.0) }"
try DelayPartials $m "x.value().abs() > 25.0" "x.value().abs() > 24.0"
try DelayPartials $m "!galileo || h.value() >= 100.0" "!galileo || h.value() > 100.0"
try DelayPartials $m "peak / e * 1.0e11" "peak * 1.0e11 / e"
try DelayPartials $m "-(p.sunspots * 0.014 + p.hm_f2 * 0.008) + 6.705" "-(p.sunspots * 0.014) + (-(p.hm_f2 * 0.008) + 6.705)"
try DelayPartials $m "p.hm_f2 * 0.113 / p.b2" "p.hm_f2 / p.b2 * 0.113"
try DelayPartials $m "x.value() < 1.0 { return T::from(-90.0); }" "x.value() < 1.0 { return latitude.to_degrees(); }"
try DelayPartials $m "while y.value() < 1.0 { y = y + columns; }" "if y.value() < 0.0 { y = y + columns; }"
try DelayPartials $m "if x.value() < 5e-11 { return z[1]; }" ""
try DelayPartials $m "a.value().abs() * tolerance" "a.value().abs() * 0.5 * tolerance"
try DelayPartials $m "piece(1.0e-2, at(1.0e6), at(2.0e6))" "piece(1.0e-6, at(1.0e6), at(2.0e6))"
try DelayPartials $m "self.perigee.value() < 1.0e-3" "self.perigee.value() < 1.0"
try DelayPartials $m "c_rec * c_sat * cl).at_most(1.0)" "c_rec * c_sat * cl)"
try DelayPartials $m "if c.value() < SMALL { T::ZERO }" "if false { T::ZERO }"
try DelayPartials $m "if polar(latitude) || vertical" "if vertical"
try DelayPartials src/ionosphere/partials.rs "m.field_content(&m.day(utc, date.date), &point" "m.field_content(&m.day(utc, date.date.shifted(60.0)), &point"
try DelayPartials src/troposphere/mapping.rs "(day + (1.0 - first_day(latitude.value())))" "(day + 1.0 - first_day(latitude.value()))"
try DelayPartials src/troposphere/mapping.rs "(sine + (tan + b).inverse() * a).inverse()" "(sine + U::from(a) / (tan + b) * 1.0000000000000002).inverse()"
try DelayPartials src/troposphere/mapping.rs "let p: [[T; 13]; 13] = field_legendre(Scalar::sin(latitude));" "let p: [[T; 13]; 13] = super::legendre(sin(latitude.value())).map(|p| p.map(T::from));"
try DelayPartials src/troposphere/mapping.rs "if point.altitude.value() < 0.0 { T::ZERO } else { point.altitude }" "point.altitude"
try DelayPartials src/troposphere/mod.rs "let square = -t.square() + 1.0;" "let square = (T::ONE - t) * (T::ONE + t);"
try DelayPartials src/math/gradient.rs "let p = fast::powi(self.v, n - 1);
        self.compose(p * self.v," "let p = fast::powi(self.v, n - 1);
        self.compose(fast::powi(self.v, n),"
m=src/ionosphere/klobuchar.rs
try DelayPartials $m "((turns + 0.11) / 0.0137).inverse()" "T::from(0.0137) / (turns + 0.11)"
try DelayPartials $m "at_most((point.latitude * pi.inverse() + psi * c).at_least(-0.416), 0.416)" "(point.latitude * pi.inverse() + psi * c).at_least(-0.416)"
try DelayPartials $m "larger(72000.0, polynomial" "larger(80000.0, polynomial"
try DelayPartials $m "x.value().abs() < 1.570" "x.value().abs() < 1.575"
m=src/ionosphere/partials.rs
try DelayPartials $m "a + TWO_PI" "a + PI"
try DelayPartials src/ellipsoid/field.rs "signed(delta.sqrt(), line.abscissa(close))" "delta.sqrt()"
try DelayPartials src/ellipsoid/field.rs "missing.value().abs() <= 1.0e-6" "missing.value().abs() <= 1.0e-3"
try DelayPartials $m "/ (dt[0] - dt[1])" "* (dt[0] - dt[1]).inverse()"
try DelayPartials $m "if file.slanted { content }" "if !file.slanted { content }"
try DelayPartials $m "larger(0.0, content) / Scalar::sin(" "content / Scalar::sin("
try DelayPartials $m "+ p[n][m] * turns[m].0 * self.sin[n][m])" "+ p[n][m] * self.sin[n][m] * turns[m].0)"
try DelayPartials $m "FieldGeodetic::fixed(base);" "FieldGeodetic::fixed(&Geodetic { longitude: base.longitude * (1.0 + 1e-15), ..*base });"
try DelayPartials src/ionosphere/mod.rs "elevation.abs() < 1.0e-5 &&" "false &&"
try DelayPartials src/ionosphere/vtec.rs "r < 0.0 && -across > tan(FRAC_PI_2 + r)" "false"
try DelayPartials src/ionosphere/vtec.rs "if content <= 0.0 { 0.0 }" "if !(content > 0.0) { 0.0 }"
try DelayPartials src/ellipsoid/lines.rs "if climb(&last) <= 0.0 { return Ok(last); }" ""
try DelayPartials src/ellipsoid.rs "l => normalize_angle(l, 0.0) }" "l => l }"
m=src/displacement/mod.rs
try Displacement $m "velocity.scale(date.since(since))" "velocity.scale(date.since(since) / 86400.0 * 86400.0)"
try Displacement $m "m.date <= date" "m.date < date"
try Displacement $m "!only_last || Some(m.date) == last" "true"
try Displacement $m "log(1.0 + t)" "(1.0 + t).ln()"
try Displacement $m "1.0 - exp(-t)" "-(-t).exp_m1()"
try Displacement $m "Axis::East => station.east(), Axis::North => station.north()" "Axis::East => station.north(), Axis::North => station.east()"
try Displacement $m ".scale(m.amplitude * factor)" ".scale(factor).scale(m.amplitude)"
try Displacement src/ellipsoid.rs "Vector3::new(-cl * s, -sl * s, c)" "Vector3::new(-cl * s, -sl * s, -c)"
m=src/atmosphere/mod.rs
try Force $m "Self::Predicted(f) => f.at(utc, date) }" "Self::Predicted(f) => f.at(utc, date.shifted(1.0)) }"
try Force $m "Self::Predicted(f) => f.for_dtm2000(date)" "Self::Predicted(f) => f.for_dtm2000(date.shifted(1.0))"
m=src/atmosphere/forecast.rs
try EarthModels $m "self.means.get(i)?" "self.means.get(i + 1)?"
try EarthModels $m "(first..=last).map" "(first..last - 41).map"
m=src/atmosphere/gradient/mod.rs
try DensityGradient $m "if matches!(self, Self::HarrisPriester { .. }) { Instant::from(at.date) } else { at }" "at"
try DensityGradient $m "half2 * half.pow(exponent - 2.0)" "half.pow(exponent)"
try DensityGradient $m "((cl2 * -e2 + 1.0).inverse() * (1.0 - e2)).sqrt()" "(T::from(1.0 - e2) / (cl2 * -e2 + 1.0)).sqrt()"
try DensityGradient $m "altitude - *altitude) / -scale).exp()" "altitude - *altitude) * (-1.0 / *scale)).exp()"
try DensityGradient $m "normalize_angle(longitude.v, 0.0)" "longitude.v"
try DensityGradient $m "at.date.shift + date.since(day.midnight)" "at.date.shift + day.sec"
try DensityGradient $m "(date.shift + in_day.to_f64()) / JULIAN_DAY" "(date.shift + in_day.to_f64()) * (1.0 / JULIAN_DAY)"
try DensityGradient $m "let solar_time = solar_time - (solar_time.value() / 24.0).floor() * 24.0;" ""
try DensityGradient $m "T::from(high[k] / low[k]).power(part)" "(part * (crate::math::fast::log(high[k]) - crate::math::fast::log(low[k]))).exp()"
m=src/atmosphere/gradient/jacchia_bowman.rs
try DensityGradient $m "self.t = T::ZERO;" ""
try DensityGradient $m "if dz.value() <= 0.0 {" "if dz.value() <= 0.1 {"
try DensityGradient $m "let to = if km.value() < 105.0" "let to = if km.value() <= 105.0"
try DensityGradient $m "let below = if km.value() < 500.0" "let below = if km.value() <= 500.0"
try DensityGradient $m "if t.value() >= 24.0 { t - 24.0 }" "if t.value() >= 48.0 { t - 24.0 }"
try DensityGradient $m "c.square() * c.sqrt()" "c.pow(2.5)"
try DensityGradient $m "if size.value() > 1.0e-6 { wave * size }" "if true { wave * size }"
try DensityGradient $m "km * (C[3] * f10b) + km * C[2]" "km * (C[3] * f10b + C[2])"
try DensityGradient $m "b1(km / 100.0 * b2())" "b1(km * b2() / 100.0)"
m=src/atmosphere/gradient/dtm2000.rs
try DensityGradient $m "(c * 5.5 * p50 - p40 * 2.5) / 3.0" "(c * 5.5 * p50 - p40 * 2.5) * (1.0 / 3.0)"
try DensityGradient $m "even.rows[i] * COUPLED[i] + 1.0" "even.rows[i] + 1.0"
try DensityGradient $m "(19, p10, half_odd)" "(19, p10, year_odd)"
try DensityGradient $m "((km + RADIUS).inverse() * (BASE + RADIUS))" "((BASE + RADIUS) * (km + RADIUS).inverse().value())"
m=src/atmosphere/gradient/msis.rs
try DensityGradient $m "if lowest { d2 * q * q } else { d2 * q.square() }" "d2 * q.square()"
try DensityGradient $m "if alt.value() > ZMIX {" "if alt.value() > 62.0 {"
try DensityGradient $m "if y.value() < -10.0 { dd }" "if y.value() < -9.0 { dd }"
try DensityGradient $m "(self.magnetic, self.faded) = (ap, faded);" "(self.magnetic, self.faded) = (apd, faded);"
try DensityGradient $m "if ground.value() < ZN2[0] {" "if ground.value() <= ZN2[0] {"
try DensityGradient src/math/scalar.rs "(self.log() * p).exp()" "self.pow(p.value())"
try DensityGradient src/math/gradient.rs "self.compose(less * self.v, p * less)" "self.compose(fast::pow(self.v, p), p * less)"
m=src/math/scalar.rs
try Clocks $m "self.v == b.v && self.d.iter()" "self.d.iter()"
try Clocks $m "a.to_bits().abs_diff(b.to_bits()) <= 1" "a == b"
m=src/time/field.rs
try Clocks $m "{ self.shift - other.shift + self.date.since(other.date) }" "{ other.shift - self.shift + self.date.since(other.date) }"
m=src/time/interpolation.rs
try Clocks $m "<= self.threshold;" "< self.threshold;"
m=src/clocks.rs
try Clocks $m "dt * (dt * self.acceleration + self.rate) + self.bias" "dt * dt * self.acceleration + dt * self.rate + self.bias"
try Clocks $m "None if terms.len() < 2 => U::ZERO" "None if terms.is_empty() => U::ZERO"
try Clocks $m "s.0 <= at.date" "s.0 < at.date"
try Clocks $m "|a, b| a - b" "|a, b| b - a"
try Clocks $m "Ok([a.max(c), b.min(d)])" "Ok([a.max(c), b.max(d)])"
try Clocks $m "spans.get(last + 1).map_or" "spans.get(last).map_or"
try Clocks $m "v * (i + order - k) as f64" "v * (i + k + 1) as f64"
try Clocks $m "while n > 1 && term(n - 1).is_zero() { n -= 1; }" ""
try Clocks $m "|v, i| t * v + term(i)" "|v, i| term(i) + t * (v + 0.0)"
try Clocks $m "s.acceleration.value().is_nan()" "s.acceleration.value() == 0.0"
try Clocks $m "[s.bias, s.rate, s.acceleration * half]" "[s.bias, s.rate, s.acceleration]"
try Clocks $m "if x.same(*x0) { return Err(Error::new(Hipparchus::DuplicatedAbscissaDivisionByZero, [x.value().into()])); }" ""
try Clocks $m "(x - *x0).inverse() * (top - *y0)" "(x - *x0).inverse() * top - (x - *x0).inverse() * *y0"
try Clocks $m "T::from(j as f64) * powers[j - 1]" "powers[j - 1]"
m=src/analytical/partials/mod.rs
try Matrices $m "tolerance: 1.0e-13, .." "tolerance: 1.0e-11, .."
try Matrices $m "if date != last {" "if date != last || date == start.date {"
try Matrices $m "let Some([p, v]) = state(dt) else { (*out, rows) = ([[f64::NAN; N]; 6], [[0.0; N]; 6]); continue };" "let Some([p, v]) = state(dt) else { *out = [[f64::NAN; N]; 6]; continue };"
try Matrices $m "fn over_plain(self, b: f64) -> Self { self * (1.0 / b) }" "fn over_plain(self, b: f64) -> Self { Self(self.0 / b) }"
try Matrices $m "Self(self.0 * b.0.inverse())" "Self(self.0 / b.0)"
try Matrices $m "if N == 7 { Gradient::variable(6, m2) } else { number(m2) }" "number(m2)"
try Matrices $m "let (s, c) = if h.value() == 0.0 { node.sin_cos() } else { (hy / h, hx / h) };" "let (s, c) = node.sin_cos();"
try Matrices src/orbits/smooth.rs "let sigma = p.dot(v) / mu.sqrt();" "let sigma = p.dot(v) * mu.sqrt().inverse();"
try Matrices src/orbits/smooth.rs "const LARGEST: f64 = 1.0e3;" "const LARGEST: f64 = 1.0e2;"
m=src/analytical/partials/brouwer_lyddane.rs
try Matrices $m "let w22 = over(open * ecf.plus(2.0), n2);" "let w22 = open * ecf.plus(2.0) / n2;"
try Matrices $m "if self.i_long[0].value().is_finite() { i1 = i1 + c2g * self.i_long[0]; }" "i1 = i1 + c2g * self.i_long[0];"
try Matrices $m "if e.value() >= MAX_ECCENTRICITY { T::from(MAX_ECCENTRICITY) } else " ""
try Matrices $m "else if e.value() <= 0.0 { T::ZERO } " ""
try Matrices $m "(self.rates[0] + one) * turn" "(self.rates[0] * turn + turn)"
m=src/analytical/partials/eckstein_hechler.rs
try Matrices $m "shift.value().abs() > 1.0e-12" "shift.value().abs() > 1.0e-9"
m=src/analytical/partials/moving.rs
try Matrices $m "Self { v: self.v * b.v, d: T::combine([self.d, self.v], [b.v, b.d]) }" "Self { v: self.v * b.v, d: self.d * b.v + self.v * b.d }"
try Matrices $m "d: self.d.over(s * 2.0)" "d: self.d.over(s)"
m=src/tle/partials/mod.rs
try TleMatrices $m "let ratio = (n * 60.0).inverse() * XKE;" "let ratio = number(XKE) / (n * 60.0);"
try TleMatrices $m "Gradient::variable(6, bstar)" "number(bstar)"
try TleMatrices $m "((a.inverse() * T::from(MU)).sqrt() / a" "((T::from(MU) / a).sqrt() / a"
try TleMatrices $m "perigee.value() <= 98.0 { T::from(20.0) }" "perigee.value() <= 98.0 { perigee.plus(-78.0) }"
try TleMatrices $m "perigee.value() < 220.0" "perigee.value() < 219.5"
try TleMatrices $m "coef / psisq.pow(3.5)" "coef / (psisq * psisq * psisq * psisq.sqrt())"
try TleMatrices $m "e.value() < 1e-6 { T::from(1e-6) }" "e.value() < 1e-6 { e }"
try TleMatrices $m "tempa - h.d2 * t2 - h.d3 * t3" "tempa - (h.d2 * t2 + h.d3 * t3)"
try TleMatrices $m "c1 * 12.0 * d3" "c1 * 12.001 * d3"
try TleMatrices $m "root * (esin / r) * XKE" "root * esin / r * XKE"
try TleMatrices $m "f.value().abs() < 1e-12" "f.value().abs() < 1e-13"
m=src/tle/partials/deep.rs
try TleMatrices $m "beta0.inverse() * (s3 * -0.5)" "s3 * -0.5 / beta0"
try TleMatrices $m "c.1 * 3.0" "c.1 * 3.0000000001"
try TleMatrices $m "(2.0 * 1.7891679E-6), base" "1.7891679E-6, base"
try TleMatrices $m "let g201 = (-e.plus(-0.64)" "let g201 = (-(e.plus(-0.64) * 1.0000001)"
try TleMatrices $m "d1 * xldot * half_sq" "d1 * half_sq"
try TleMatrices $m "self.xinc.value().abs() >= 0.2" "self.xinc.value().abs() >= 0.1"
try TleMatrices $m "-self.xnode * sinis * pinc" "self.xnode * sinis * pinc"
try TleMatrices $m "t > cur.time || cur.time < 0.0" "t > 0.0 || cur.time < 0.0"
try TleMatrices $m "omgdot: c.omgdot, d:" "omgdot: number(c.omgdot.v), d:"
m=src/analytical/partials/moving.rs
try GnssMatrices $m "* (inverse * inverse) }" "* inverse * inverse }"
m=src/gnss/partials.rs
try GnssMatrices $m "let corrections = message.corrections(|i, v| if N == 6 { number(v) } else { Gradient::variable(6 + i, v) });" "let corrections = message.corrections(|_, v| number(v));"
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
m=src/gnss/factory.rs
try GnssFit $m "correction(\"GnssDeltaN0Dot\", -46)" "correction(\"GnssDeltaN0Dot\", -45)"
try GnssFit $m "of(\"GnssEccentricity\", 1.0e-8, -24" "of(\"GnssEccentricity\", 1.0e-7, -24"
try GnssFit $m "correction(\"GnssClock0\", -26)" "correction(\"GnssClock0\", -27)"
try GnssFit $m "[a, n, n, i, node," "[a, n, m.motion[1], i, node,"
try GnssFit $m "self.values[k] = limited(value, least, most);" "self.values[k] = limited(value, least, f64::INFINITY);"
try GnssFit $m "        self.references[k] = value;" "        self.references[k] = self.values[k];"
try GnssFit $m "GnssDate::new(week, self.values[TIME], self.calendar, self.rollover)" "GnssDate::new(week, self.values[TIME], self.calendar, None)"
try GnssFit $m "if self.message.toc.seconds.is_nan() { self.message.toc = toe; }" "self.message.toc = toe;"
try GnssFit $m "        self.mu = orbit.mu;
" ""
try GnssFit $m "Some(Orbiting { message, mu: self.mu })" "Some(Orbiting::from(message))"
try GnssFit $m "if message.accuracy.is_nan() { factory.message.accuracy = f64::NAN; }" "factory.message.health = message.health;"
try GnssFit $m "orbit.variables.angle() && turned" "orbit.variables.angle() && false && turned"
try GnssFit $m "        satellite.orbit_at(toe, &self.frame.from_earth(earth, toe)).ok()?;" ""
m=src/gnss/partials.rs
try GnssFit $m "turn(&frame.from_earth(earth, message.toe.date), fixed_by(mu," "turn(&frame.from_earth(earth, message.toe.date), fixed_by(mu * 1.0f64.next_up(),"
m=src/gnss/orbit.rs
try GnssFit $m "let rooted = self.elements[1] != 1.0;" "let rooted = true;"
m=src/conversion/navigation.rs
try GnssFit $m "v.norm().is_nan() { Ok([p, v]) } else { " ""
try GnssFit $m "(6, self.kinds()[k].name)" "(k, \"\")"
try GnssFit $m "(self.values()[k] - u.first) / u.scale" "0.0"
try GnssFit $m "let (p, v) = stopped.position_velocity(p, v); [p, v]" "[p, v]"
try GnssFit $m "        for (&k, &x) in free.iter().zip(&fit.values) { self.set(k, x); }
" ""
try GnssFit $m "        at(satellite.message.toe.date)?;
" ""
m=src/conversion.rs
try GnssFit $m "self.search(start, &few, &mut model)?" "self.search(&vec![0.0; unknowns.len()], &few, &mut model)?"
m=src/covariance/along.rs
try Covariance $m "(Own::Cartesian(Some(q)), Variables::Equinoctial(kind)) => converted(q, mu, kind)," "(Own::Cartesian(Some(_)), Variables::Equinoctial(_)) => variables.jacobian_from_cartesian(p, v, mu)?,"
try Covariance $m "Vector3::PLUS_K.angle(self.position.cross(self.velocity))" "2.0 * q.hx.hypot(q.hy).atan()"
try Covariance $m "check(&k).ok()?;" ""
try Covariance $m "orbit.convert(&orbit.convert(&propagate(&first?, transition), CARTESIAN, r.about).ok()?, r.about, r.to)" "orbit.convert(&propagate(&first?, transition), CARTESIAN, r.to)"
try Covariance $m "Own::Keplerian(Keplerian::from_state(p, v, mu, Anomaly::Eccentric)?)" "Own::Cartesian(None)"
try Covariance $m "converted(Equinoctial::from_keplerian(&k, Anomaly::True), mu, kind)" "variables.jacobian_from_cartesian(p, v, mu)?"
try Covariance $m "Orbit::of(k, Own::Keplerian(k), field.mu)" "Orbit::of(k, Own::Keplerian(k), start.mu)"
try Covariance $m "let c = c.shifted(mu, dt);" "let c = c.shifted(mu, dt * (1.0 + f64::EPSILON));"
try Covariance $m "|(p, v)| Orbit::cartesian(p, v, tle::MU)" "|(p, v)| Orbit::cartesian(p, v, 3.986004418e14)"
try Covariance $m "(Own::Circular(c), Variables::Circular(kind)) => c.jacobian(kind, mu, p, v).matrix()," ""
m=src/orbits/circular.rs
try Covariance $m "let i = 2.0 * atan((q.hx * q.hx + q.hy * q.hy).sqrt());" "let i = 2.0 * atan(q.hx.hypot(q.hy)) * (1.0 + f64::EPSILON);"
try Covariance $m "Self { longitude: c.angle(Anomaly::True) + c.node, kind: Anomaly::True," "Self { longitude: c.angle(Anomaly::Mean) + c.node, kind: Anomaly::Mean,"
# the last number before a whole turn
try FieldOfView src/math/sphere/arcs.rs "{ normalize_angle(phase, PI) }" "{ if phase >= TWO_PI { phase - TWO_PI } else { phase } }"
# signs of zero
try Frame src/frames/mod.rs "rate: Vector3::ZERO + polar.apply(spin.rate)" "rate: polar.apply(spin.rate)"
try EarthFrames src/frames/realizations.rs "spin: Spin::IDENTITY }.then(&Spin { rotation, rate: self.rate }.into())" "spin: Spin { rotation, rate: self.rate } }"
# derivatives that do not exist, and a thrust whose square is zero
try Partials src/math/matrix.rs "|d| d.abs() <= threshold) { return None; }" "|d| !(d.abs() > threshold)) { return None; }"
try Partials src/propagation/partials/mod.rs "{ y[c] = f64::NAN; }" "{ y[c] = 0.0; }"
try Partials src/propagation/maneuvers.rs "if burn.thrust == 0.0 && !none" "if burn.nominal == 0.0 && !none"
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
m=src/gnss/refit.rs
try StateChange $m "if a > 0.0 || known && !o.forced { return Ok(o); }" "if a.abs() > 0.0 { return Ok(o); }"
try StateChange $m "if a > 0.0 || known && !o.forced" "if a > 0.0 || !o.forced"
try StateChange $m "message.elements = first_guess(&message, p, v, orbit.mu);" ""
try StateChange $m "Self { message, mu: orbit.mu };" "Self { message, mu: self.mu };"
try StateChange $m "earth.gcrf_to_itrf(self.message.toe.date, None)" "earth.gcrf_to_itrf(date, None)"
try StateChange $m "length(&rest[..3]) < 1.0e-6 && length(&rest[3..]) < 1.0e-9" "length(&rest[..3]) < 1.0e-6"
try StateChange $m "if step.iter().any(|d| d.abs() <= 1.0e-12) { return Err(Hipparchus::SingularMatrix.into()); }" "return Err(Hipparchus::SingularMatrix.into());"
try StateChange $m "factor *= 0.5" "factor *= 0.25"
try StateChange $m "i - (c2 * ic + s2 * is)" "i - c2 * ic + s2 * is"
try StateChange $m "+ message.system.earth_rate() * message.toe.seconds" ""
CASES="1000 2 NAVIGATION_EME"
try StateChange $m "if mismatched(message.elements[0], message.elements[1]) { return Err(wrong_conic(message.elements[0], message.elements[1])); }" "if mismatched(message.elements[0], message.elements[1]) { message.elements = [f64::NAN; 6]; }"
CASES=
try StateChange src/ffi/flights.rs "if !self.position.x.is_nan()" "if false"
m=src/events/flying.rs
try Impulse $m "Self::Restart | Self::Impulse { aim: Aim::Chaser { .. }, .. } => Ok(*old)," 'Self::Restart | Self::Impulse { aim: Aim::Chaser { .. }, .. } => Err(Error::told("")),'
try Impulse src/control/aim.rs "Ok(if forward { delta_v } else { -delta_v })" "Ok(delta_v)"
try Impulse $m "exp(-sign * cost.of(delta_v) / (G0 * isp))" "exp(-cost.of(delta_v) / (G0 * isp))"
try Impulse $m "mass: old.mass + mass, " ""
try Impulse $m "rotation.apply_inverse(delta_v)" "rotation.apply(delta_v)"
try Impulse $m "frozen: true, " ""
try Impulse $m "turned: None, at, " "turned: None, "
try Impulse $m "        self.recent = [const { None }; 4];
" ""
try Impulse $m "for l in &mut self.live { l.restart(self.to >= new.date); }" ""
try Impulse $m "self.flight.reset_from(&new, self.forward," "self.flight.reset_from(&new, true,"
try Impulse $m "Self { p: from_elements, " "Self { p, "
try Impulse $m "(from_elements != p).then_some(p)" "None"
try Impulse $m "(flight.start, flight.below) = (end.date, end.date);" ""
try Impulse $m "action == Action::Stop && self.watches[event].effect.is_some()" "self.watches[event].effect.is_some()"
try Impulse $m "self.change(last, &at, effect).map_err(|why| Halt { date, why })?;" "self.change(last, &at, effect).map_err(|why| Halt { date, why })?.shifted(0.001);"
m=src/analytical/flight.rs
try Impulse $m "values[i] = normalize_angle(values[i], self.values[i]);" ""
try Impulse $m "values[5] = normalize_angle(values[5], self.angle_alone(kind)?);" ""
try Impulse $m "values[5] = normalize_angle(values[5], self.angle_alone(kind)?);" "if values[1] < 1.0 { values[5] = normalize_angle(values[5], self.angle_alone(kind)?); }"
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
try Effects $f "if let Ok((angle, _)) = orbit.angle(Anomaly::Mean) { values[5] = angle; }" ""
try Effects $f "mass: self.mass_ratio * state.mass" "mass: state.mass"
f=src/stored.rs
try Effects $f "(mu / a0).sqrt() / a0) * j2" "(without.mu / a0).sqrt() / a0) * j2"
try Effects $f "4.0 - 5.0 * sin * sin" "4.0 - 5.0 * (sin * sin)"
try Effects $f "-node * tan(i0)" "-node * sin / cos"
try Effects $f "-7.5 * c * sin * cos" "-7.5 * c * (sin * cos)"
try Effects $f "?.shifted(-0.001)?" "?"
try Effects $f "effect(date.shifted(0.001)," "effect(date,"
try Effects $f "if date <= self.date && !self.before" "if date <= self.date"
try Effects $f "let along = (self.perigee_rate + self.node_rate) * dt;" "let along = self.perigee_rate * dt + self.node_rate * dt;"
try Effects $f "o.angle(Anomaly::True)?.0 + along" "o.values[5] + along"
f=src/analytical/flight.rs
try Effects $f "Self { start: self.initial_date(), below" "Self { below"
try Effects $f "self.start = if self.effects.is_some() { start } else { self.below };" "self.start = self.below;"
try Effects $f "(self.start, self.given) = (if self.effects.is_some() { start } else { date }," "(self.start, self.given) = (date,"
try Effects $f "facing: Some(plain.orbit)" "facing: None"
try Effects $f "parts.iter().rev().min_by_key" "parts.iter().min_by_key"
try Effects $f "if dates[0] >= last[0]" "if dates[0] > last[0]"
try Effects $f "spans.change(dates[0], flight.clone(), true);" "spans.change(dates[1], flight.clone(), true);"
try Effects src/events/flying.rs "facing: None, turned: None, at," "turned: None, at,"
try Effects src/events/flying.rs "scene.attitude.is_defined(p, v)" "true"
try Effects src/ffi/flights.rs "if !self.equinoctial[0][0].is_nan()" "if false"
try Effects src/orbits/orbit.rs "&& Keplerian::new(values, Anomaly::Mean).angle(Anomaly::True).is_nan()" "&& false"
s=src/frames/shift.rs
try Measurement $s "-y.at(date), -y.rate" "-Drift { since: x.since, ..y }.at(date), -y.rate"
try Measurement $s "about(Vector3::PLUS_K, self.meridian.at(date)" "about(Vector3::PLUS_K, -self.meridian.at(date)"
try Measurement $s "-x.at(date), -x.rate" "-x.at(date), x.rate"
try Measurement $s "-x.rate).then(&about(Vector3::PLUS_I, -y.at(date), -y.rate)))" "-x.rate)).then(&about(Vector3::PLUS_I, -y.at(date), -y.rate))"
try Measurement $s "rate: axis.scale(rate)" "rate: axis.scale(0.0 * rate)"
try Measurement $s "7.292115146706979e-5" "7.292115e-5"
try Measurement $s "ut1_utc) + TimeOffset::from_f64(self.meridian.at(date) / RATE)" "ut1_utc + self.meridian.at(date) / RATE)"
try Measurement $s "self.meridian.at(date) / RATE" "self.meridian.offset / RATE"
m=src/displacement/mod.rs
try Measurement src/frames/shift.rs "|s| known.then(&s.spin(date))" "|_| known"
try Measurement $m "shift.map_or(p, |s| s.spin(date).rotation.revert().apply(p))" "p"
try Measurement $m "|s| s.ut1_tai(earth, date).to_f64()" "|_| earth.ut1_tai(date, &earth.eop.at(date))"
m=src/measurements.rs
try Measurement $m "s.spin(date).inverse().then(&known)" "s.spin(date).then(&known)"
try Measurement $m "s.spin(date).inverse().then(&known)" "Spin { rate: Vector3::ZERO, ..s.spin(date).inverse() }.then(&known)"
try Measurement $m "displacement(m, earth, self.shift()," "displacement(m, earth, None,"
try Estimation $m "self.with_clock(self.clock.changed(first, now)).on_shifted_earth(shift)" "self.with_clock(self.clock.changed(first, now))"
try Estimation $m "{ emitter: emitter.changed(9, 22, now) },
        Kind::BistaticRangeRate" "{ emitter: emitter.changed(9, 16, now) },
        Kind::BistaticRangeRate"
m=src/measurements/partials.rs
try Measurement $m "(angle * 0.5).sin_cos()" "(angle * -0.5).sin_cos()"
try Measurement $m "next.rate + Triple(apply(next.rotation, self.rate.0))" "next.rate + self.rate"
try Measurement $m "rate: Triple([Gradient::ZERO; 3]) - Triple(apply(back, self.rate.0)) }" "rate: Triple([Gradient::ZERO; 3]) - self.rate }"
try Measurement $m "date.since(Moment::still(self.dates[k])) *" "number(date.date.since(self.dates[k])) *"
try Measurement $m "-self.values[3]).then(Turn::about(0, -angle(2), -self.values[5])))" "-self.values[3])).then(Turn::about(0, -angle(2), -self.values[5]))"
try Measurement $m "shift[(i - WITHOUT_SHIFT) % EarthShift::COUNT]" "place(i)"
try Measurement $m "let again = Moment { date: handed_on(date.date, measured.date), ..date };" "let again = date;"
try Measurement $m "if chosen >> (j - 6) & 1 == 0 { 0.0 } else { row.d" "if j < 22 && chosen >> (j - 6) & 1 == 0 { 0.0 } else { row.d"
try Measurement $m "let second = place(&second, other);
            let [down, up, out, start]" "let second = Place::new(&second, earth, unknowns, other, None);
            let [down, up, out, start]"
try Measurement $m "self.known_from(Turn { rotation: revert(to_itrf(self.earth, date)), rate: Triple([Gradient::ZERO; 3]) }, date).rotation" "revert(to_itrf(self.earth, date))"
try Measurement $m "ambiguity: 27 }" "ambiguity: 15 }"
m=src/measurements/correction/atmosphere.rs
try Correction $m "there.shift().map_or(back.rotation, |s| back.rotation.compose(s.spin(date).inverse().rotation, Convention::FrameTransform))" "back.rotation"
try Correction $m "difference(shift[k], 10.0 * EarthShift::SCALE," "difference(shift[k], EarthShift::SCALE,"
try Correction $m "s[k] = within(at, station.limits.shift[k])" "s[k] = at"
try Correction $m "WITHOUT_SHIFT + first - 6)" "WITHOUT_SHIFT)"
try Correction src/measurements/correction/angles.rs "Some(std::array::from_fn(|k| WITHOUT_SHIFT + k))" "None"
try Estimation src/estimation.rs "o.found.iter().rposition(" "o.found.iter().position("
try Measurement src/ffi/measurements.rs "self.moves[1], self.shifts[1]" "self.moves[1], self.shifts[0]"
try Generation src/ffi/measurements.rs "self.moves[0], self.shifts[0]" "self.moves[0], EarthShift::NONE"
# older parts of the library, which had few errors here; CASES is empty where a comparison takes no number of cases or its own one
CASES=300000
m=src/math/fast.rs
try Math $m "const SPLIT: f64 = 1073741824.0;" "const SPLIT: f64 = 536870912.0;"
try Math $m "d > -f64::MIN_POSITIVE && d < f64::MIN_POSITIVE" "false"
try Math $m "p * x2 + -0.49999999999999994" "p * x2 + -0.5"
try Math $m "b = b + t.sb + t.cb * sin_ea + t.sb * cos_eb + t.cb * sin_eb;" "b += t.sb + t.cb * sin_ea + t.sb * cos_eb + t.cb * sin_eb;"
try Math $m "b -= t.sb * sin_ea + t.sa * sin_eb + t.sb * sin_eb;" "b = b - t.sb * sin_ea - t.sa * sin_eb - t.sb * sin_eb;"
try Math $m "0x28be60db_9391054a" "0x28be60db_9391054b"
try Math $m "0x3a671c09_ad17df90" "0x3a671c09_ad17df91"
try Math $m "0x9afed7ec_00000000" "0x1afed7ec_00000000"
try Math $m "prod = prod.wrapping_add((m.wrapping_mul(s0) as u128) << 64);" "prod = prod.wrapping_add((m.wrapping_mul(s0) as u128) << 63);"
try Math $m "if xa > 1.5 {" "if xa > 1.4 {"
try Math $m "xa > 1.633123935319537E16" "xa > 1.633123935319537E15"
try Math $m "* inv) + 13.07) as i32" "* inv) + 13.0) as i32"
try Math $m "if ra == 0.0 { ra = 0f64.copysign(y); }" "if ra == 0.0 { ra = 0.0; }"
try Math $m "x < 0.0 || invx < 0.0 { PI.copysign(y) }" "x < 0.0 { PI.copysign(y) }"
try Math $m "if x < -746.0 { return 0.0; }" "if x < -745.0 { return 0.0; }"
try Math $m "if int < -709 {" "if int <= -709 {"
try Math $m "tc * extra * z + tc * extra + tc * z + tb + ta" "tc * extra * z + tc * z + tc * extra + tb + ta"
try Math $m "bits <<= 1;
        while bits" "while bits"
try Math $m "if low == 0.0 && high.is_sign_negative() { -0.0 } else { low }" "low"
try Math $m "if err.is_nan() { inv }" "if false { inv }"
try Math $m "self.full < 0.0 && e & 1 == 1 { f64::NEG_INFINITY }" "self.full < 0.0 { f64::NEG_INFINITY }"
try Math $m "(e % 3 + 2) as usize" "(e.rem_euclid(3) + 2) as usize"
try Math $m "x *= 1.8014398509481984E16;" "x *= 1.8014398509481984E16 / 8.0;"
try Math $m "if x == -0.5 { 0.0 }" "if false { 0.0 }"
try Math $m "if x - below >= 0.5 { below + 1.0 }" "if x - below > 0.5 { below + 1.0 }"
try Math $m "((a + PI - center) / TWO_PI)" "((a - center + PI) / TWO_PI)"
try Math $m "a < b || a == b && a.is_sign_negative()" "a < b"
try Math $m "a > b || a == b && a.is_sign_positive()" "a > b"
try Math $m "let round_up = m & (1 << -e) != 0;" "let round_up = false;"
try Math $m "if e > 0 { return f64::from_bits(sign" "if e >= 0 { return f64::from_bits(sign"
try Math $m "m <<= 1; e -= 1; }
        e += 1;" "m <<= 1; e -= 1; }"
try Math $m "if e < 2047 {" "if e < 2046 {"
try Math $m "if a > b + 27" "if a > b + 26"
try Math $m "if b > a + 27" "if b > a + 26"
try Math $m "two_sum(ta, (tb + ta) * z + tb)" "two_sum(ta, ta * z + tb * z + tb)"
try Math $m "} else if v > 0.25 {" "} else if v > 0.24 {"
try Math $m "let v = x.abs();
    let r = if v > 20.0 { 1.0 }" "let v = x.abs();
    let r = if v > 18.0 { 1.0 }"
try Math $m "if a > 0.167 {" "if a > 0.166 {"
try Math $m "if a > 0.097 { 8 }" "if a > 0.096 { 8 }"
try Math $m "if a > 0.036 { 6 }" "if a > 0.0355 { 6 }"
try Math $m "if a > 0.0036 { 4 }" "if a > 0.0035 { 4 }"
CASES=1000000
try Math $m "e8(0.9985313415527344, -1.0129027912496858E-9," "e8(0.9985313415527344, -1.0129027E-9,"
try Math $m "4.983191803254889E-7, -3.356118100840571E-7" "4.983191803254889E-7, -3.3561E-7"
try Math $m "(a * c).wrapping_add((b * c).wrapping_add(a * d) >> 32)" "((x as u128 * y as u128) >> 64) as u64"
try Math $m "0xc4c6628b_80dc1cd1" "0xc4c6628b_00dc1cd1"
try Math $m "let p = 0.07490822288864472;" "let p = 0.0749;"
try Math $m "x < 1.01 && x > 0.99" "x < 1.01 && x > 0.989"
try Math $m "else if self.full < 0.0 && e & 1 == 1 {" "else if self.full < 0.0 {"
try Math $m "if y_exp > 1085" "if y_exp > 1084"
try Math $m "if r == 0.0 { r * x } else { r }" "r"
try Math $m "if n < -2098 {" "if n < -2096 {"
try Math $m "if e <= -53 {" "if e <= -52 {"
try Math $m "if v >= 0.5 {" "if v >= 0.49 {"
CASES=300000
try Math $m "x < 1.01 && x > 0.99" "x < 1.011 && x > 0.99"
CASES=150
m=src/tle/model.rs
try Tle $m "} else if perigee < 220.0 {" "} else if perigee < 219.0 {"
try Tle $m "(8.0 + 3.0 * etasq * (8.0 + etasq))" "(8.0 + 3.0 * etasq * 8.0)"
try Tle $m "(2.0 * etasq - eeta * (1.0 + etasq))" "(2.0 * etasq - eeta)"
try Tle $m "3.0 - 36.0 * theta2 + 49.0 * theta4" "3.0 - 36.0 * theta2 + 48.0 * theta4"
try Tle $m "15.0 * c1sq * (2.0 * d2 + c1sq)" "15.0 * c1sq * (2.0 * d2 - c1sq)"
try Tle $m "221.0 * a0dp + 31.0 * s4" "221.0 * a0dp + 13.0 * s4"
try Tle $m "tempa - h.d2 * tsq - h.d3 * tcube - h.d4 * tfour" "tempa - h.d2 * tsq - (h.d3 * tcube + h.d4 * tfour)"
try Tle $m "templ + h.t3 * tcube + tfour * (h.t4 + t * h.t5)" "templ + h.t3 * tcube + (tfour * h.t4 + tfour * t * h.t5)"
try Tle $m "let floor = Lanes::splat(1e-6);" "let floor = Lanes::splat(1e-7);"
try Tle $m "let limit = 1.25 * e.abs();" "let limit = 1.35 * e.abs();"
try Tle $m "Lanes::splat(1e-12)" "Lanes::splat(1e-11)"
try Tle $m "if j == 0 {" "if j < 2 {"
try Tle $m "first.lt(-limit).pick(-limit, delta)" "delta"
try Tle $m "3.0 * cosi0sq - 1.0" "3.0 * cosi0sq - 1.0 + 1e-15"
try Tle $m "x1mth2 * cos2u + 1.5 * x3thm1" "1.5 * x3thm1 + x1mth2 * cos2u * (1.0 + 2e-16)"
try Tle $m "1000.0 * EARTH_RADIUS / 60.0" "1000.0 / 60.0 * EARTH_RADIUS"
m=src/tle/deep.rs
try Tle $m "const ZEL: f64 = 0.05490;" "const ZEL: f64 = 0.05491;"
try Tle $m "month: 1, day: 1 }" "month: 1, day: 2 }"
try Tle $m "- 43200, attos: 0 };" "- 43199, attos: 0 };"
try Tle $m "0.093104 - t * 6.2E-6" "0.093104 + t * 6.2E-6"
try Tle $m "if gmst < 0.0 { gmst += 86400.0; }" ""
try Tle $m "-21.0 - 9.0 * e0sq" "-21.0 + 9.0 * e0sq"
try Tle $m "h2: -2.0 * s2 * z22" "h2: 2.0 * s2 * z22"
try Tle $m "4.5236020 - 9.2422029e-4 * days" "4.5236020 - 9.2422028e-4 * days"
try Tle $m "tle.e >= 0.5 {" "tle.e >= 0.51 {"
try Tle $m "xnq < 0.0052359877 && xnq > 0.0034906585" "xnq < 0.0052 && xnq > 0.0034906585"
try Tle $m "cur.time > 0.0 && t > cur.time || cur.time < 0.0" "cur.time > 0.0 && t > 0.0 || cur.time < 0.0"
try Tle $m "let half_sq = dt * (dt / 2.0);" "let half_sq = 259200.0;"
try Tle $m "3.0 * del[2] * cd(s3, c3, P3)" "2.0 * del[2] * cd(s3, c3, P3)"
try Tle $m "sum(&first, &cd) + 2.0 * sum(&second, &cd)" "sum(&first, &cd) + sum(&second, &cd)"
try Tle $m "Lanes::splat(0.2)" "Lanes::splat(0.19)"
try Tle $m "let k = pinc * cosis + sinis;" "let k = sinis;"
try Tle $m "let dls = -s.xnode * sinis * pinc;" "let dls = s.xnode * sinis * pinc;"
try Tle $m "- s.xnode).normalize_angle(0.0)" "- s.xnode)"
try Tle $m "if e <= 0.65 {" "if e < 0.66 {"
try Tle $m "if e <= 0.715 {" "if e <= 0.71 {"
try Tle $m "if e < 0.7 {" "if e < 0.69 {"
try Tle $m "-54087.36, 31324.56" "-54087.36, 31324.65"
try Tle $m "-9064.77, 5542.21" "-9064.77, 5542.12"
try Tle $m "-242699.48, 115605.82" "-242699.48, 115605.28"
try Tle $m "0.33333333 * (-2.0 + 4.0 * ci + 6.0 * theta2)" "(-2.0 + 4.0 * ci + 6.0 * theta2) / 3.0"
m=src/tle/elements.rs
try Tle $m "l2.int(63, 5)? as i32" "l2.int(63, 4)? as i32"
try Tle $m "* PI / 43200.0" "* (PI / 43200.0)"
CASES=300
m=src/tle/model.rs
try Tle $m "if perigee < 156.0 {" "if perigee < 155.0 {"
try Tle $m "if perigee <= 98.0 { 20.0 }" "if perigee <= 97.0 { 20.0 }"
try Tle $m "if e <= 1e-4 { (0.0, 0.0) }" "if e < 1e-4 { (0.0, 0.0) }"
try Tle $m "TWO_PI / (xn0dp * 1440.0) >= 1.0 / 6.4" "TWO_PI / (tle.mean_motion * 60.0 * 1440.0) >= 1.0 / 6.4"
m=src/tle/deep.rs
try Tle $m "(0.00826..=0.00924).contains(&xnq)" "(0.00836..=0.00924).contains(&xnq)"
try Tle $m "(0.00826..=0.00924).contains(&xnq)" "(0.00826..=0.00914).contains(&xnq)"
try Tle $m "xnq < 0.0052359877 && xnq > 0.0034906585" "xnq < 0.0052359877 && xnq > 0.0036"
m=src/tle/elements.rs
try Tle $m "if y > 2056 { y - 100 }" "if y >= 2056 { y - 100 }"
m=src/tle/model.rs
try Tle $m "(1.0 / 3.0 + delta1 * (1.0 + 134.0 / 81.0" "(1.0 / 3.0 + delta1 * (1.0 + 133.0 / 81.0"
try Tle $m "395.0 * theta4" "394.0 * theta4"
m=src/tle/deep.rs
try Tle $m "let flat = tle.i < PI / 60.0;" "let flat = tle.i < PI / 60.1;"
try Tle $m "let last = left.is_nan() || left.abs() <= STEP;" "let last = left.is_nan() || left.abs() <= 2.0 * STEP;"
try Tle $m "cur.time < 0.0 && t < cur.time" "cur.time < 0.0"
try Tle $m "-0.95489237761529999" "-0.95489237761539999"
try Tle $m "-6.0 + 6.60937 * e0sq" "-6.0 + 6.60927 * e0sq"
m=src/tle/elements.rs
try Tle $m "if s.is_empty() { Ok(0) } else { s.parse()" "if s.is_empty() { Ok(1) } else { s.parse()"
try Tle $m ".trim().replace(' ', \"0\")" ".replace(' ', \"0\")"
try Tle $m "* PI / 1.86624e9" "/ 1.86624e9 * PI"
try Tle $m "* PI / 5.3747712e13" "/ 5.3747712e13 * PI"
try Tle $m "b\"ABCDEFGHJKLMNPQRSTUVWXYZ\"" "b\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\""
m=src/tle/model.rs
try Tle $m "for j in 0..10 {" "for j in 0..4 {"
CASES=400
m=src/frames/conventions.rs
try EarthFrames $m "Dual::constant(a.angle[5])" "Dual::constant(a.angle[4])"
try EarthFrames $m "seconds: -89_726_370, attos: 0" "seconds: -89_726_400, attos: 0"
try EarthFrames $m "bool { date >= Epoch(" "bool { date > Epoch("
try EarthFrames $m "in_day - JULIAN_DAY * rint(in_day / JULIAN_DAY)" "in_day - JULIAN_DAY * (in_day / JULIAN_DAY).floor()"
try EarthFrames $m "ERA_RATE + polynomial_rate(minus_era, tc)" "ERA_RATE"
try EarthFrames $m "+ self.projected_nutation(date, n, dd_psi) + n.complement }" "+ (self.projected_nutation(date, n, dd_psi) + n.complement) }"
try EarthFrames $m "[(dx - c * dy) / (sine * opc2), (dy + c * dx) / opc2]" "[(dx - c * dy) / sine / opc2, (dy + c * dx) / opc2]"
try EarthFrames $m "* cos(obliquity[0]) - polynomial(chi, tc)" "* cos(polynomial(obliquity, tc)) - polynomial(chi, tc)"
try EarthFrames $m "0.0000140 * ARC_SECOND]" "0.0000141 * ARC_SECOND]"
try EarthFrames $m "0.0011130 * ARC_SECOND]" "0.0011131 * ARC_SECOND]"
m=src/frames/mod.rs
try Frame $m "- self.rate.cross(p))" "- self.rate.cross(p).scale(1.0 + 1e-15))"
try EarthFrames $m "ERA_1A * rest + ERA_1B * (whole + rest)" "ERA_1A * rest + ERA_1B * dt"
try EarthFrames $m "let (xc, xs, yc, ys) = (xr * cos, xr * sin, y * cos, y * sin);
        Rotation::normalized(z * (xc + ys)," "let (xc, xs, yc, ys) = (xr * cos, xr * sin, y * cos, y * sin);
        Rotation::normalized(z * xc + z * ys,"
try EarthFrames $m "* (1.0 - e.lod / JULIAN_DAY);" "- 7.292115146706979e-5 * e.lod / JULIAN_DAY;"
try EarthFrames $m "date.since(Epoch::J2000) / JULIAN_CENTURY);
        turn" "(date.since(Epoch::J2000) + 64.184) / JULIAN_CENTURY);
        turn"
try EarthFrames $m "const S_PRIME_RATE: f64 = -47e-6" "const S_PRIME_RATE: f64 = -47.00001e-6"
m=src/frames/earth.rs
try EarthFrames $m "Self::Mod if earth.eop.conventions == Conventions::Iers1996 && earth.eop.corrected" "Self::Mod if earth.eop.conventions == Conventions::Iers1996"
try EarthFrames $m "nutation(conventions, self.tc, n.psi + *dd_psi, n.epsilon + *dd_epsilon)" "nutation(conventions, self.tc, n.psi + Dual::constant(dd_psi.v), n.epsilon + *dd_epsilon)"
try EarthFrames $m "43200, attos: 0 });" "43201, attos: 0 });"
try EarthFrames $m "0.17202179573714597e-1 * days" "0.17202179573714596e-1 * days"
try EarthFrames $m "+ TWO_PI * part) % TWO_PI" "+ TWO_PI * part)"
try EarthFrames $m "-7.292115146705209e-5" "-7.292115146705208e-5"
try EarthFrames $m "from.turning() != to.turning()" "to.turning()"
m=src/frames/poisson.rs
try EarthFrames $m "high[k] + (low[k] + polynomial(sums[k].polynomial, tc))" "high[k] + low[k] + polynomial(sums[k].polynomial, tc)"
try EarthFrames $m "if planets { 15 } else { 6 }" "if planets { 14 } else { 6 }"
try EarthFrames $m "{ s = s + col(k) * a[k]; }" "{ if k != 5 { s = s + col(k) * a[k]; } } s = s + col(5) * a[5];"
try Frame $m "Self::sidereal(conventions, date, 32.184)" "Self::sidereal(conventions, date, 37.0)"
m=src/frames/eop.rs
try EarthFrames $m "if e.ut1_utc - first > 0.9 {" "if e.ut1_utc - first > 1.0 {"
try EarthFrames $m "if e.date.shifted(-1.0) <= date" "if e.date <= date"
try EarthFrames $m "if before_leap { dut } else { dut + 1.0 }" "dut"
try EarthFrames $m "i.saturating_sub((N - 1) / 2) + N" "i.saturating_sub(N / 2) + N"
try EarthFrames $m "if a.date <= date && date <= b.date" "if a.date <= date && date < b.date"
try EarthFrames $m "if a.date <= date && date <= b.date" "if a.date < date && date <= b.date"
try EarthFrames $m "if e.lod.is_nan() { e.lod = -JULIAN_DAY * ut1; }" "if e.lod.is_nan() { e.lod = 0.0; }"
try EarthFrames $m 'columns.numbers(154, 165, Kind::Values)' 'columns.numbers(154, 164, Kind::Values)'
try EarthFrames $m "constant_rate(2, &a) * -JULIAN_DAY" "constant_rate(2, &a) * -86400.002"
m=src/frames/eop_c04.rs
try EarthFrames $m "(values[3], [values[4], values[5]], [f64::NAN; 2])" "(values[3], [values[4], values[5]], [0.0; 2])"
m=src/frames/realizations.rs
try EarthFrames $m "direct(self, other).unwrap_or_else(" "direct(self, other).filter(|_| self == ItrfVersion::I2020 || other == ItrfVersion::I2020).unwrap_or_else("
m=src/frames/tables.rs
try EarthFrames $m "&[0.40909280422232897, -2.2696552481142927E-4, -2.8604007185462624E-9, 8.789672038515888E-9]" "&[0.40909280422232897, -2.2696552481142927E-4, -2.8604007185462624E-9, 8.779672038515888E-9]"
try EarthFrames $m "-4.530099036287504E-10, 9.124193478481468E-11];" "-4.530099036287504E-10, 9.224193478481468E-11];"
m=src/frames/series.rs
try EarthFrames $m "&[0.0, 0.02438175, 5.38691E-6]" "&[0.0, 0.02438175, 5.38681E-6]"
try EarthFrames $m "&[5.311886287, 3.8133035638]" "&[5.311886287, 3.8133035639]"
m=src/frames/transform.rs
try EarthFrames $m "self.velocity + rotation.apply_inverse(next.velocity + rate.cross(next.translation))" "self.velocity + rotation.apply_inverse(next.velocity) + rotation.apply_inverse(rate.cross(next.translation))"
try EarthFrames $m "Self { translation: -p, velocity: rate.cross(p) - v, spin" "Self { translation: -p, velocity: v - rate.cross(p), spin"
m=src/frames/conventions.rs
try EarthFrames $m "&ARGUMENTS_1996, Self::Iers2003 => &ARGUMENTS_2003" "&ARGUMENTS, Self::Iers2003 => &ARGUMENTS_2003"
try EarthFrames $m "+ t * s(-0.07259)" "+ t * s(-0.07159)"
m=src/frames/mod.rs
try EarthFrames $m "const ERA_RATE: f64 = ERA_1A + ERA_1B;" "const ERA_RATE: f64 = ERA_1A * 1.00273781;"
try EarthFrames $m "s - x * y / 2.0" "s - x * y / 2.00001"
m=src/frames/earth.rs
try EarthFrames $m "days - days as i32 as f64" "days - days.floor()"
m=src/frames/poisson.rs
try EarthFrames $m "c.iter().enumerate().skip(1).rev()" "c.iter().enumerate().skip(2).rev()"
try EarthFrames $m "low[k] += (high[k] - h1) + (x[k] - x1);" "low[k] += high[k] - h1;"
try EarthFrames $m "(0.0 - c * rate[j]) * sin[j] + (0.0 + s * rate[j]) * cos[j]" "c * rate[j] * sin[j] + s * rate[j] * cos[j]"
m=src/frames/eop.rs
try EarthFrames $m '.map(|[a, _, b, _]| [a, b])' '.map(|[a, _, b, _]| [b, a])'
m=src/frames/eop_c04.rs
try EarthFrames $m "\"08\" => ItrfVersion::I2008" "\"08\" => ItrfVersion::I2005"
m=src/frames/realizations.rs
try EarthFrames $m "if angle < f64::MIN_POSITIVE { Rotation::IDENTITY }" "if angle < 1.0e-12 { Rotation::IDENTITY }"
CASES=100000
m=src/time/calendar.rs
try Time $m "y % 400 == 0 || y % 100 != 0" "y % 100 != 0"
try Time $m "365 * y + (y + 1) / 4 - 730123" "365 * y + (y + 1).div_euclid(4) - 730123"
try Time $m "(-4 * l - 2920488) / 1461" "(-4 * l - 2920489) / 1461"
try Time $m "if in_year < 32 { 1 }" "if in_year <= 32 { 1 }"
try Time $m "if month > 2 { leap }" "if month >= 2 { leap }"
try Time $m "if year < 1 {" "if year < 0 {"
m=src/time/offset.rs
try Time $m "let floor = sub.floor();" "let floor = sub.trunc();"
try Time $m "(sub - floor >= 0.5) as i64" "(sub - floor > 0.5) as i64"
try Time $m "let tail = self.attos.wrapping_add(s_rem.wrapping_mul(k_rem)) / q;" "let tail = self.attos.wrapping_add(s_rem.wrapping_mul(k_rem)).div_euclid(q);"
m=src/time/scales.rs
try Time $m "div(self.slope + NANOS)" "div(NANOS)"
try Time $m "184_000_000_000_000_000 };" "184_000_000_000_000_001 };"
try Time $m "find(|l| l.date <= date)" "find(|l| l.date < date)"
try Time $m "is_before(date, l.validity_start))" "date <= l.validity_start)"
try Time $m "60 + l.leap.seconds + l.leap.attos.min(1)" "60 + l.leap.seconds"
try Time $m "div(NANOS + slope);" "div(NANOS);"
try Time $m "seconds: -19, attos: 0" "seconds: -19, attos: 1"
try Time $m "s * (0.001658 + 2.0 * 0.000014 * c)" "s * 0.001658 + 0.000014 * 2.0 * s * c"
try Time $m "to_radians(357.53) + fast::to_radians(0.9856003) * days" "to_radians(357.53 + 0.9856003 * days)"
try Time $m "1.550519768e-8 * date.since(ORIGIN)" "1.550519768e-8 * date.since(Epoch::J2000)"
try Time $m "for _ in 0..8 {" "for _ in 0..1 {"
m=src/time/calendar.rs
try Time $m "y % 400 == 0 || y % 100 != 0" "y % 400 == 0 || y % 200 != 0"
try Time $m "if n >= -152384 {" "if n >= -152383 {"
try Time $m "if n >= -152384 {" "if n >= -152385 {"
try Time $m "} else if n > -730122 {" "} else if n > -730123 {"
try Time $m "} else if n > -730122 {" "} else if n > -730121 {"
try Time $m "(4 * l + 2921948)" "(4 * l + 2921949)"
try Time $m "(1582, 10, 5)" "(1582, 9, 5)"
CASES=2000
m=src/time/mod.rs
try Frame $m "TimeOffset::new(-33, 816" "TimeOffset::new(-33, 815"
m=src/time/scales.rs
try Frame $m "tc * (0.093104 + tc * -0.0000062)" "tc * (0.093104 - tc * -0.0000062)"
try Frame $m "TimeOffset::from_f64(gmst) + ut1.offset_from_tai(date);" "TimeOffset::from_f64(gmst + ut1.offset_from_tai(date).to_f64());"
CASES=100000
m=src/time/calendar.rs
try Time $m "(400 * l + 292194288)" "(400 * l + 292193888)"
CASES=2000
m=src/time/scales.rs
try Frame $m "if o.seconds < 0 { o.seconds.wrapping_sub(43200) % 86400 + 43200 }" "if o.seconds < -129600 { o.seconds.wrapping_sub(43200) % 86400 + 43200 }"
m=src/time/iso.rs
try TimeFiles $m "Some(i) if i > 0 =>" "Some(i) if i > 8 =>"
try TimeFiles src/time/calendar.rs "(0..62).contains(&second.seconds)" "(0..61).contains(&second.seconds)"
try TimeFiles src/time/calendar.rs "first + offset - if offset > 3 { 7 } else { 0 }" "first + offset"
try TimeFiles $m "[b'W', w @ .., b'-', d] =>" "[b'w', w @ .., b'-', d] =>"
try TimeFiles $m "rest[..n.min(18)]" "rest[..n.min(17)]"
try TimeFiles $m "[] | [b'Z'] => 0," "[] | [b'Z', ..] => 0,"
try TimeFiles src/time/calendar.rs "} else if days > 363 {" "} else if days > 364 {"
try TimeFiles $m "if n == 0 { return None; }" ""
try TimeFiles src/time/calendar.rs "self.j2000_day().wrapping_add(6) % 7" "self.j2000_day().wrapping_add(7) % 7"
try TimeFiles $m "* if *sign == b'-' { -1 } else { 1 }" ""
CASES=300
m=src/propagation/events.rs
try NumericalEvent $m "if forward { self.next_up() } else { self.next_down() }" "if forward { self.next_up().next_up() } else { self.next_down() }"
CASES=60
try Event $m " Epoch::shifted(self, if forward { f64::EPSILON / 2.0 }" " Epoch::shifted(self, if forward { f64::EPSILON }"
try Event $m "if (d >= 0.0) == (x <= 0.5 * d) {" "if x <= 0.5 * d {"
CASES=300
try NumericalEvent $m "{ checks }.ceil() as i32" "{ checks }.floor() as i32"
try NumericalEvent $m "if T::number(b.1) == 0.0 || self.positive" "if self.positive"
try NumericalEvent $m "if positive(next.1) == self.positive { at = next; } else { (before, after) = ((a.0, again), Some(next)); }" "at = next;"
try NumericalEvent $m "if positive(a.1) != positive(again) {" "if false {"
try NumericalEvent $m "if self.forward { (left, right) } else { (right, left) };" "(left, right);"
try NumericalEvent $m "if before.0 == next.0 {" "if false {"
try NumericalEvent $m "stop: if T::is_zero(before.1) { before.0 } else { after.0 }" "stop: after.0"
try NumericalEvent $m "stop: if T::is_zero(before.1) { before.0 } else { after.0 }, after" "stop: before.0, after"
try NumericalEvent $m "&& old != self.pending.map(|p| p.t);" ";"
try NumericalEvent $m "if !sooner(heap[child], heap[at], states) { break; }" "if sooner(heap[at], heap[child], states) { break; }"
try NumericalEvent $m "while k > 0 && sooner(heap[k], heap[(k - 1) / 2], states)" "while k > 0 && !sooner(heap[(k - 1) / 2], heap[k], states)"
try NumericalEvent $m "if wanted == increasing => return" "if wanted != increasing => return"
try NumericalEvent $m "(s.t0, s.g0, s.positive) = (pending.after.0," "(s.t0, s.g0, s.positive) = (pending.t,"
CASES=
m=src/displacement/mod.rs
try Displacement $m "const H3: f64 = 0.292;" "const H3: f64 = 0.291;"
try Displacement $m "[0.6078, -0.0006]" "[0.6078, 0.0006]"
try Displacement $m "const L_IMAGINARY: [f64; 2] = [-0.0007, -0.0007];" "const L_IMAGINARY: [f64; 2] = [-0.0007, -0.0008];"
try Displacement $m "[r4 * m, r4 * m * radius]" "[r4 * m, r4 * (m * radius)]"
try Displacement $m "factor3: ratio3 / (r2 * r2)" "factor3: ratio3 / r2 / r2"
try Displacement $m "let f = (z2 - 0.5 * rho2) / r2;" "let f = 1.5 * sin2 - 0.5;"
try Displacement $m "(7.5 * dot2 - 1.5)" "(7.5 * dot2 - 1.0)"
try Displacement $m "sun.0 + moon.0 + sun.1 + moon.1" "sun.0 + sun.1 + moon.0 + moon.1"
try Displacement $m "+ -0.75 * H_IMAGINARY[1] * cos2 * both(|b| b.cos2, 2);" "+ -0.75 * H_IMAGINARY[1] * cos2 * both(|b| b.cos2, 3);"
try Displacement $m "+ -0.25 * L1[1] * sin_2phi * both(|b| b.p22, 3);" "+ 0.25 * L1[1] * sin_2phi * both(|b| b.p22, 3);"
try Displacement $m "+ L1[0] * sin * cos_2phi * both(|b| b.p21, 0)" "+ L1[0] * (sin * cos_2phi) * both(|b| b.p21, 0)"
try Displacement $m "-0.25 * L1[1] * sin_2phi * sin * both(|b| b.p22, 2)" "-0.25 * L1[1] * sin_2phi * both(|b| b.p22, 2)"
try Displacement $m "[up_d + (1.5 * sin2 - 0.5) * z[0], north_d" "[up_d + 1.5 * (sin2 - 1.0 / 3.0) * z[0], north_d"
try Displacement $m "let factor = (1.25 / PI).sqrt();" "let factor = (5.0 / (4.0 * PI)).sqrt() * (1.0 + 2e-16);"
m=src/displacement/ocean.rs
try Displacement $m "(2, 1), (2, 2), (2, 0), (2, 3), (1, 3)" "(2, 1), (2, 2), (2, 3), (2, 0), (1, 3)"
try Displacement $m "(0, 2), (0, 1), (0, 0)];" "(0, 0), (0, 1), (0, 2)];"
try Displacement $m "[PI, 0.5 * PI, 0.0][species]" "[PI, -0.5 * PI, 0.0][species]"
try Displacement $m "rate[g].0[j].max(knots[0]).min(knots[knots.len() - 1])" "rate[g].0[j]"
try Displacement $m "take_while(|&&k| k <= r)" "take_while(|&&k| k < r)"
try Displacement $m "o.after[g].0[j] = r - knots[i];" "o.after[g].0[j] = (r - knots[i]) * (1.0 + 2e-16);"
try Displacement $m "rows[k][column] * sin / scale;" "rows[k][column] * (sin / scale);"
try Displacement $m "AMPLITUDES[MAIN[species][j]].abs()" "AMPLITUDES[MAIN[species][j]]"
try Displacement $m "((c(3) * t + c(2)) * t + c(1)) * t + c(0)" "(c(3) * t + c(2)) * (t * t) + c(1) * t + c(0)"
try Displacement $m "*total += amplitude * size * cos; }" "*total += amplitude * (size * cos); }"
try Displacement $m "for j in (0..n).rev() {" "for j in (1..n).rev() {"
try Displacement $m "- h[j] * (next[k] + 2.0 * c) / 3.0;" "- h[j] / 3.0 * (next[k] + 2.0 * c);"
try Displacement $m "strip_prefix(\"RADI TANG\").unwrap_or(rest)" "strip_prefix(\"RADI TANG\")?"
m=src/displacement/tables.rs
try Displacement $m "4.22E-4, 8.55E-4" "4.32E-4, 8.55E-4"
try Displacement $m "8.55E-4, -2.23E-4" "8.65E-4, -2.23E-4"
try Displacement $m "-3.21E-4, -0.004921" "-3.31E-4, -0.004921"
try Displacement $m "-9.25E-4, -5.97E-4" "-9.25E-4, -5.17E-4"
try Displacement $m "-8.9E-5, 5.0E-5" "-8.9E-5, 5.1E-5"
try Displacement $m "(0, -2.2E-4, 1.0E-5)" "(0, -2.3E-4, 1.0E-5)"
try Displacement $m "(28, -1.0E-5, -1.1E-4)" "(28, -1.1E-5, -1.1E-4)"
try Displacement $m "(28, -1.0E-5, 0.0)" "(28, -1.1E-5, 0.0)"
try Displacement $m "(0, -1.1E-4, -2.0E-4)" "(0, -1.2E-4, -2.0E-4)"
try Displacement $m "(4, 7.000000000000001E-5, 2.3E-4)" "(4, 7.100000000000001E-5, 2.3E-4)"
try Displacement $m "(3, -3.0E-5, -5.0E-5)" "(3, -3.1E-5, -5.0E-5)"
m=src/displacement/mod.rs
try Displacement $m "if rho == 0.0 { (0.0, 1.0) }" "if rho == 0.0 { (0.6, 0.8) }"
try Displacement $m "b.factor2 * 0.5 * h2 * (3.0 * dot2 - 1.0)" "b.factor2 * 0.5 * (h2 * (3.0 * dot2 - 1.0))"
m=src/magnetic.rs
try Magnetic $m "let key = (year * 100.0) as i32;" "let key = (year * 100.0).round() as i32;"
try Magnetic $m "[g + dt * dg, h + dt * dh]" "[g + dt * dg, h + dt * dg]"
try Magnetic $m "model.degree.max(other.degree)" "model.degree"
try Magnetic $m "[a[0] + factor * (b[0] - a[0]), a[1]" "[a[0] * (1.0 - factor) + factor * b[0], a[1]"
try Magnetic $m "(n - m + 1) * if m == 1 { 2 } else { 1 }" "(n - m + 1) * if m >= 1 { 2 } else { 1 }"
try Magnetic $m "((n - 1) * (n - 1) - m * m) as f64" "((n - 1) * (n - 1) - m) as f64"
try Magnetic $m "0.0066943799901413169961" "0.00669437999014132"
try Magnetic $m "* (1.0 + n as f64) * (p[0] * t.norm)" "* (1.0 + n as f64) * p[0] * t.norm"
try Magnetic $m "(t.g * s - t.h * c) * m as f64 * (p[0] * t.norm)" "(t.g * s - t.h * c) * (m as f64 * p[0] * t.norm)"
try Magnetic $m "if cos_phi.abs() > 1.0e-10 {" "if cos_phi.abs() > 0.0 {"
try Magnetic $m "for n in 1..=self.degree {
            power *= ratio;
            if n > 1" "for n in 1..self.degree {
            power *= ratio;
            if n > 1"
try Magnetic $m "(before, p) = (p, sine * p - k * before);" "(before, p) = (p, sine * p + k * before);"
try Magnetic $m "((n - 1) * (n - 1) - 1) as f64" "((n - 1) * (n - 1)) as f64"
try Magnetic $m "((1.0 - x) * (1.0 + x)).sqrt()" "(1.0 - x * x).sqrt()"
try Magnetic $m "row[n - 1] = [x * q[0], x * q[1] - z * q[0]];" "row[n - 1] = [x * q[0], x * q[1]];"
try Magnetic $m "row[n] = [z * q[0], z * q[1] + x * q[0]];" "row[n] = [z * q[0], x * q[0] + (z * q[1]) * (1.0 + 2e-16)];"
try Magnetic $m "cm * s + sm * c, cm * c - sm * s" "sin(m as f64 * longitude), cos(m as f64 * longitude)"
try Magnetic $m "total: NT * field.norm()" "total: field.scale(NT).norm()"
m=src/refraction.rs
try Magnetic $m "(pressure / 101000.0) * (283.0 / temperature)" "pressure / 101000.0 * 283.0 / temperature"
try Magnetic $m "e > -2.0 && e < 89.89" "e >= -2.0 && e < 89.89"
try Magnetic $m "e < 89.89" "e <= 89.89"
try Magnetic $m "factor * (1.02 / tan(to_radians(e + 10.3 / (e + 5.11))) / 60.0)" "factor * (0.017 / tan(to_radians(e + 10.3 / (e + 5.11))))"
try Magnetic $m "-PI / 30.0, PI / 4.0, 1e-5, 1e-10" "-PI / 30.0, PI / 4.0, 1e-5, 1e-9"
try Magnetic $m "p.abs() < (0.5 * q * before).abs()" "p.abs() < (q * before).abs()"
try Magnetic $m "else if fu <= fv ||" "else if fu < 0.0 * fv ||"
m=src/displacement/ocean.rs
try Displacement $m 'Geodetic::normalized(to_radians(site[1]), to_radians(site[0]), site[2])' 'Geodetic::normalized(to_radians(site[1]), to_radians(site[0]), 0.0 * site[2])'
try Displacement $m 'if numbers::<11>(line).is_some() { how.lost(i + 1, "numbers without a site, which are lost")?; }' ""
try Displacement $m "v.gt(Lanes::splat(1e-100)) & v.lt" "v.lt"
m=src/magnetic.rs
try Magnetic $m "(year % 100 != 0 || year % 400 == 0)" "year % 100 != 0"
try Magnetic $m '.wrapping_add(day.wrapping_sub(1))' '.wrapping_add(day)'
try Magnetic $m "in_year as f64 / (365.0 + leap as f64)" "in_year as f64 / 365.0"
try Magnetic $m 'year_with_decimals(day, month, year), epoch + 5.0)' 'epoch, epoch + 5.0)'
try Magnetic $m 'if n <= secular_degree && m <= secular_degree {' 'if n < secular_degree && m <= secular_degree {'
try Magnetic $m "models.reverse();" ""
try Magnetic $m "if model.epoch >= year || year.is_nan()" "if model.epoch > year || year.is_nan()"
try Magnetic $m "if year < model.from || year > model.to {
            Err(Error::new(Orekit::OutOfRangeTimeTransform, [(&*model.name).into(), plain(model.epoch).into(), year.into(), model.from.into(), model.to.into()]))
        } else { Ok(()) }" "if year > model.to {
            Err(Error::new(Orekit::OutOfRangeTimeTransform, [(&*model.name).into(), plain(model.epoch).into(), year.into(), model.from.into(), model.to.into()]))
        } else { Ok(()) }"
try Magnetic $m "(self.epoch * 100.0 + 0.5).floor()" "(self.epoch * 100.0).floor()"
try Magnetic $m "zonal = zonal * (2 * n - 1) as f64 / n as f64;" "zonal *= (2 * n - 1) as f64 / n as f64;"
try LocalFrames $m "[field, field.cross(reference)]" "[field, reference]"
try LocalFrames $m "if a == Vector3::ZERO {" "if a.x == 0.0 || v == Vector3::ZERO {"
try LocalFrames $m "to_ground.inverse().rotation.apply(" "to_ground.rotation.apply("
try LocalFrames $m "p.norm() - Ellipsoid::WGS84.radius" "p.norm() - 6371000.0"
CASES=4000
m=src/time/scales.rs
try TimeFiles $m "div_euclid(1440)" "div_euclid(1441)"
CASES=
m=src/refraction.rs
try Magnetic $m "elevation < lowest => at_lowest" "elevation < lowest - 1e-6 => at_lowest"
try Magnetic $m "elevation < lowest => at_lowest" "elevation <= lowest + 1e-9 => at_lowest"
m=src/propagation/events.rs
# the sign at the start of a search differs from the one before in one of these; what happens where two searches start at the same time, and the last
# digits of a threshold, count only where a state changes: NumericalEvent looks at them
CASES="700 time"
try Event $m "if positive(a.1) != positive(again) {" "if false {"
CASES="200 date,time"
try Event $m "if before.0 == next.0 {" "if false {"
CASES=300
try NumericalEvent $m "if T::seconds(r.since(t)).abs() > self.event.threshold { r.next(!self.forward) } else { r }" "r"
try NumericalEvent $m "if a.0.is_at(b.0) {" "if false {"
try NumericalEvent $m "sooner(heap[right], heap[left], states)" "!sooner(heap[left], heap[right], states)"
try NumericalEvent $m "if !self.earliest.is_some_and(|e| self.before(at.0, e)) {" "if true {"
CASES="200 date,time"
try Event $m "let half = self.t0.shifted(self.threshold * if self.forward { 0.5 } else { -0.5 }" "let half = self.t0.shifted(self.threshold * if self.forward { -0.5 } else { 0.5 }"
try Event $m "if T::seconds(to.0.since(self.t0)).abs() < self.event.threshold" "if T::seconds(to.0.since(self.t0)).abs() < 60.0"
try Event $m "            before = b;" "            before = a;"
CASES=300
try NumericalEvent $m "        let d = self.threshold;" "        let d = self.threshold * 2.0;"
try NumericalEvent $m "if a.0.is_at(b.0) {" "if a.0.is_at(b.0) && T::is_zero(a.1) {"
CASES=
m=src/analytical/dual.rs
try Analytical $m "(Self { v: s, d: c * self.d }, Self { v: c, d: -s * self.d })" "(Self { v: s, d: c * self.d }, Self { v: c, d: s * self.d })"
try Analytical $m "d: sum_of_products(self.d, b.v, self.v, b.d) } }" "d: self.d * b.v + self.v * b.d } }"
try Analytical $m "Self { v: self.v * inv, d: sum" "Self { v: self.v / b.v, d: sum"
try Analytical $m "* (inv * inv) }" "* inv * inv }"
m=src/analytical/mod.rs
try Analytical $m "if a < radius {" "if a < radius - 1.0e5 {"
try Analytical $m "search.tolerance * (1.0 + hypot(hx, hy))" "search.tolerance * (1.0 + hypot(ex, ey))"
try Analytical $m "search.tolerance * PI];" "search.tolerance * 2.0 * PI];"
try Analytical $m "delta[5] = normalize_angle(delta[5], 0.0);" ""
try Analytical $m "for _ in 0..search.limit {" "for _ in 0..search.limit + 1 {"
try Analytical $m "|(d, s)| d.abs() < s)" "|(d, s)| d.abs() <= s * 1.1)"
try Analytical $m "if x[1] * x[1] + x[2] * x[2] >= 1.0 { return" "if false { return"
try Analytical $m "+ 1.0 + ex * c + ey * s))" "+ (1.0 + ex * c + ey * s)))"
m=src/analytical/eckstein_hechler.rs
try Analytical $m "if h == 0.0 { sin_cos(node) } else { (hy / h, hx / h) }" "sin_cos(node)"
try Analytical $m "eccentric + (self.ey * c - self.ex * s)" "eccentric + self.ey * c - self.ex * s"
try Analytical $m "if shift.abs() <= 1.0e-11 { return Ok(x); }" "if shift.abs() <= 1.0e-8 { return Ok(x); }"
try Analytical $m "if s2 < 1.0e-10 { return" "if s2 < 1.0e-9 { return"
try Analytical $m "(s2 - 4.0 / 5.0).abs() < 1.0e-3" "(s2 - 4.0 / 5.0).abs() < 1.1e-3"
try Analytical $m "if e2.sqrt() > 0.1 { return" "if e2.sqrt() > 0.101 { return"
try Analytical $m "129.0 / 8.0 * s4 - 297.0 / 32.0 * s6" "129.0 / 8.0 * s4 - 297.0 / 33.0 * s6"
try Analytical $m "(10.0 - 35.0 * s2 + 26.25 * s4)" "(10.0 - 35.0 * s2 + 26.0 * s4)"
try Analytical $m "3.28125 * g6 * (2.0 - 9.0 * s2 + 8.25 * s4)" "3.28125 * g6 * (2.0 - 9.0 * s2 + 8.2 * s4)"
try Analytical $m "- 48.75 * s4 + 27.5 * s6)" "- 48.75 * s4 + 27.6 * s6)"
try Analytical $m "qc * -11.0 / 80.0 * s4" "qc * 11.0 / 80.0 * s4"
try Analytical $m "269.5 * s4 - 183.75 * s6" "269.5 * s4 - 183.5 * s6"
try Analytical $m "kl: kh / s1" "kl: kh * (1.0 / s1)"
try Analytical $m "+ c4 * k[6] + s5 * k[7] + c6 * k[8]" "+ c4 * k[6] + (s5 * k[7] + c6 * k[8])"
try Analytical $m "sum([xs1, yc1, s2, xs3 - yc3, ql], self.latitude)" "sum([xs1, yc1, s2, yc3 - xs3, ql], self.latitude)"
try Analytical $m "(start + rate * turn.value()).normalize_angle(PI)" "(start + rate * turn.value()).normalize_angle(0.0)"
try Analytical $m "gt(Lanes::splat(1.0e-12));" "gt(Lanes::splat(1.0e-11));"
try Analytical $m "(s, c) = (T::pick(running, s_next, s), T::pick(running, c_next, c));" "(s, c) = (s_next, c_next);"
m=src/analytical/brouwer_lyddane.rs
try Analytical $m "const MAX_ECCENTRICITY: f64 = 0.999999;" "const MAX_ECCENTRICITY: f64 = 0.9999999;"
try Analytical $m "ci2 * (385.0 + n * (360.0 + 45.0 * n))" "ci2 * (385.0 + n * (360.0 + 46.0 * n))"
try Analytical $m "(5.0 - 3.0 * n2) * (3.0 - 7.0 * ci2)" "((5.0 - 3.0 * n2) * (3.0 - 7.0 * ci2))"
try Analytical $m "/ (3.0 * n0 * (1.0 + l_rate))" "/ (3.0 * n0)"
try Analytical $m "(33.0 + 200.0 * ct)" "(33.0 + 201.0 * ct)"
try Analytical $m "let kf = 35.0 / 1152.0;" "let kf = 35.0 / 1153.0;"
try Analytical $m "ci * (2.0 - 5.0 * ci)" "ci * (2.0 - 4.0 * ci)"
try Analytical $m "if self.i_long[0].is_finite() { i1" "if true { i1"
try Analytical $m "(w22 + 1.0 / 3.0) * s23" "(w22 + 0.333333333333) * s23"
try Analytical $m "* (1.0 / (2.0 * ci2));" "/ (2.0 * ci2);"
try Analytical $m "+ dt * dt_m2).normalize_angle(0.0)" "+ dt_m2 * dt * 2.0).normalize_angle(0.0)"
try Analytical $m "if check(&k).is_err() { return [f64::NAN; 6]; }" ""
try Analytical $m "if k.a * (1.0 - k.e) < 0.0" "if k.a * (1.0 - k.e) < 0.0 && k.a > 0.0"
try Analytical $m "for i in 0..=12 {" "for i in 0..=11 {"
try Analytical $m "(0..=10).fold(1.0" "(0..=9).fold(1.0"
try Analytical $m "(1.0 - (ex2 + ey2)).sqrt()" "(1.0 - ex2 - ey2).sqrt()"
try Analytical $m "Lanes::splat(0.1).le(e1 + x * x / 6.0)" "Lanes::splat(0.05).le(e1 + x * x / 6.0)"
try Analytical $m "let near = m.abs().lt(Lanes::splat(1.0 / 6.0));" "let near = m.abs().lt(Lanes::splat(0.0));"
try Analytical $m "const K3: f64 = 6.0 * PI - 1.0;" "const K3: f64 = 6.0 * PI + 1.0;"
try Analytical $m "term *= square * (1.0 / (d * (d + 1.0)));" "term = term * square / (d * (d + 1.0));"
m=src/analytical/dual.rs
try Analytical $m "d: self.d / (2.0 * s) } }" "d: self.d / s } }"
try Analytical $m "d: -self.d * (i * i) } }" "d: -self.d * i } }"
m=src/analytical/eckstein_hechler.rs
try Analytical $m "- 175.0 * q * g6 * s2 * (1.0" "- 175.0 * (q * g6) * s2 * (1.0"
try Analytical $m "qe * 21.0 / 80.0 * s4" "qe * (21.0 / 80.0) * s4"
m=src/analytical/brouwer_lyddane.rs
try Analytical $m "if e >= 1.0 { return Err(too_eccentric(e)); }" ""
m=src/analytical/eckstein_hechler.rs
try Analytical $m "i: 2.0 * atan(h), node" "i: 2.0 * atan(h * (1.0 + 2e-16)), node"
m=src/analytical/brouwer_lyddane.rs
try Analytical $m "let left = m.lt(Lanes::splat(0.0));" "let left = m.lt(Lanes::splat(0.3));"
try Analytical $m "let near = m.abs().lt(Lanes::splat(1.0 / 6.0));" "let near = m.lt(Lanes::splat(1.0 / 6.0));"
try Analytical $m "Lanes::splat(0.1).le(e1 + x * x / 6.0)" "Lanes::splat(0.01).le(e1 + x * x / 6.0)"
m=src/analytical/mod.rs
try Analytical $m "if (i - PI).abs() < 1.0e-10 {" "if (i - PI).abs() < 1.0e-4 {"
CASES=4
m=src/propagation/gravity.rs
try Propagation $m "if m == 1 { 3f64.sqrt() }" "if m == 0 { 3f64.sqrt() }"
try Propagation $m "let j = if m == 0 { 2.0 } else { 1.0 };" "let j = 1.0;"
try Propagation $m "((n - m) as f64) * (n + m + 1) as f64;" "((n - m) * (n + m)) as f64;"
try Propagation $m "(2 * (m + 1)) as f64 / (j * f(n)).sqrt()" "(4 * (m + 1) * (m + 1)) as f64 / (j * f(n))"
try Propagation $m "(((n + m + 2) * (n - m - 1)) as f64 / (j * f(n))).sqrt()" "((n + m + 2) as f64 * ((n - m - 1) as f64 / (j * f(n)))).sqrt()"
try Propagation $m "e: row(&|n| (f(n) / j).sqrt())," "e: row(&|n| f(n).sqrt() / j.sqrt()),"
try Propagation $m "let r2 = x * x + y * y + z * z;" "let r2 = z * z + x * x + y * y;"
try Propagation $m "z / rho);
        let u2 = u * u;" "z / r / (rho / r));
        let u2 = u * u;"
try Propagation $m "for k in 0..len { d[k] = mt * p0[k] - e[k] * u * p1[k]; }" "for k in 0..len { d[k] = mt * p0[k] - e[k] * (u * p1[k]); }"
try Propagation $m "for i in 0..2 { b[i] -= n_r[k] * v[i]; }" "for i in 0..2 { b[i] -= n_r[k] * v[i + 2]; }"
try Propagation $m "value = value * u + s * a[1] + c * a[0];" "value = value * u + c * a[0] + s * a[1];"
try Propagation $m "dl = dl * u + m * (c * a[1] - s * a[0]);" "dl = dl * u + (m * c * a[1] - m * s * a[0]);"
try Propagation $m "let dr = mu_r * dr - value * mu_r / r;" "let dr = mu_r * (dr - value / r);"
try Propagation $m "dr * (x / r) + dl * (-y / rho2) + dt" "dr * (x / r) - dl * (y / rho2) * (1.0 + 2e-16) + dt"
try Propagation $m "dt * (-rho / r2))" "dt * (-u / r))"
try Propagation $m "self.a_r_n[n] = self.a_r_n[n / 2] * self.a_r_n[n - n / 2];" "self.a_r_n[n] = self.a_r_n[n - 1] * a_r;"
try Propagation $m "self.n_r[n] = n as f64 / r;" "self.n_r[n] = n as f64 * (1.0 / r);"
try Propagation $m "let (p, q) = (m / 2, m - m / 2);" "let (p, q) = (m - 1, 1);"
CASES=
try Magnetic $m "w.p0[n] = g * t * w.p1[n] - h * u2 * w.p2[n];" "w.p0[n] = g * t * w.p1[n] - h * (u2 * w.p2[n]);"
try Magnetic $m "sums[i] += p * a * k[i];" "sums[i] += p * (a * k[i]);"
try Magnetic $m "value = value * u + w.sin[row.m] * sums[1] + w.cos[row.m] * sums[0];" "value = value * u + w.cos[row.m] * sums[0] + w.sin[row.m] * sums[1];"
try Magnetic $m "self.mu * scalb(value, SCALING) / r" "self.mu / r * scalb(value, SCALING)"
CASES=100
m=src/propagation/gravity/hessian.rs
try ForcePartials $m "*nn = n_r * (n + 1) as f64 / r;" "*nn = n_r * ((n + 1) as f64 / r);"
try ForcePartials $m "d2[k] = m * (t_u * d[k] - p0[k] / u2) - e[k] * u * d1[k];" "d2[k] = m * (t_u * d[k] - p0[k] / u2) - e[k] * u * d[k];"
try ForcePartials $m "for i in 0..4 { b[i] -= n_r[k] * v[i]; }" "for i in 0..4 { b[i] -= n_r[k] * v[i]; } b[3] *= 1.0 + 1e-15;"
try ForcePartials $m "h[3] = h[3] * u - m * m * (s * a[1] + o * a[0]);" "h[3] = h[3] * u - m * (m * (s * a[1] + o * a[0]));"
try ForcePartials $m "h[4] = h[4] * u + m * (o * a[3] - s * a[2]);" "h[4] = h[4] * u + m * (o * a[3] + s * a[2]);"
try ForcePartials $m "h[0] - 2.0 * g[0] / r, h[1]" "h[0] - g[0] / r, h[1]"
try ForcePartials $m "let r2 = rho2 + z * z;" "let r2 = z * z + x * x + y * y;"
try ForcePartials $m "let r2 = rho2 + z2;" "let r2 = z2 + rho2 * (1.0 + 2e-16);"
try ForcePartials $m "let (xr3, yr3, zr3) = (x / r / r2, y / r / r2, z / r / r2);" "let (xr3, yr3, zr3) = (x / (r * r2), y / (r * r2), z / (r * r2));"
try ForcePartials $m "let k = 3.0 * rho2 + z2;" "let k = 2.0 * rho2 + r2;"
try ForcePartials $m "g[2] * (-x * y * z * k / rho3_r4)" "g[2] * (-(x * z) * y * k / rho3_r4)"
try ForcePartials $m "g[2] * (y * (rho2 - z2) / rho_r4)" "g[2] * (y * ((rho2 - z2) / rho_r4))"
try ForcePartials $m "g[2] * (2.0 * rho * zr3 / r)" "g[2] * (2.0 * rho * (zr3 / r))"
CASES=4
m=src/propagation/gravity.rs
try Propagation $m "((2 * m + 1) as f64 / (2.0 * m as f64)).sqrt()" "((2 * m + 1) as f64).sqrt() / (2.0 * m as f64).sqrt()"
try Propagation $m "const SCALING: i32 = 930;" "const SCALING: i32 = 1000;"
CASES=
m=src/troposphere/gpt.rs
try Troposphere $m "((day + 1 - 28) as f64 / 365.25)" "((day - 28) as f64 / 365.25)"
try Troposphere $m "let height = max(point.altitude - undulation, 0.0);" "let height = point.altitude - undulation;"
try Troposphere $m "pow(1.0 - height * 0.0000226, 5.225) * 100.0" "(pow(1.0 - height * 0.0000226, 5.225) * 100.0)"
try Troposphere $m "temperature + -6.5e-3 * height + 273.15" "temperature + (273.15 - 6.5e-3 * height)"
try Troposphere $m "Self::Gpt2 => 6, Self::Gpt2w => 8" "Self::Gpt2 => 6, Self::Gpt2w => 7"
try Troposphere $m "if self.version != Seasonal::Gpt3 { return" "if self.version == Seasonal::Gpt2 { return"
try Troposphere $m "Date { year: year - 1, month: 12, day: 31 }, hour: 0" "Date { year, month: 1, day: 1 }, hour: 0"
try Troposphere $m "normalize_angle(point.longitude, self.nodes[0].longitude + PI)" "normalize_angle(point.longitude, PI)"
try Troposphere $m ".min((self.latitudes.n - 2) as f64)" ".min((self.latitudes.n - 1) as f64)"
try Troposphere $m "(self.since_start(utc, date) / JULIAN_YEAR) * 2.0 * PI" "self.since_start(utc, date) * (2.0 * PI / JULIAN_YEAR)"
try Troposphere $m "if west + j == self.longitudes.n { TWO_PI }" "if west + j >= self.longitudes.n - 1 { TWO_PI }"
try Troposphere $m "q * pressure / (0.622 + 0.378 * q)" "q * (pressure / (0.622 + 0.378 * q))"
try Troposphere $m "a: [value(AH) * 0.001, value(AW) * 0.001],
            gradients: std::array::from_fn(|i| if" "a: [value(AH) / 1000.0, value(AW) * 0.001],
            gradients: std::array::from_fn(|i| if"
try Troposphere $m "l.values[GRADIENTS + i] * 0.00001" "l.values[GRADIENTS + i] / 100000.0"
try Troposphere $m "+ m[3] * c2 + m[4] * s2; }" "+ (m[3] * c2 + m[4] * s2); }"
try Troposphere $m "(1.0 + 0.6077 * (values[Q] * 0.001))" "(1.0 + 0.6077 * 0.001 * values[Q])"
try Troposphere $m "self.values[TEMPERATURE] + self.values[DT] * 0.001 * self.height" "self.values[TEMPERATURE] + self.values[DT] * (0.001 * self.height)"
m=src/troposphere/vienna.rs
try Troposphere $m 'Lines(text).enumerate() {' 'Lines(text).collect::<Vec<_>>().into_iter().rev().enumerate() {'
try Troposphere $m 'nodes[..size].rchunks(longitudes.len())' 'nodes[..size].chunks(longitudes.len())'
try Troposphere $m "normalize_angle(longitude, PI)" "normalize_angle(longitude, 0.0)"
try Troposphere $m 'let mut f = fields(line).skip(2);' 'let mut f = fields(line).skip(1);'
m=src/troposphere/weather.rs
try Troposphere $m "-1.9121316e-2) + 33.93711047 + -6343.1645 / t" "-1.9121316e-2) + (33.93711047 + -6343.1645 / t)"
try Troposphere $m "c * c * 5.6e-7 + 1.00062" "c * c * 5.6e-7 + 1.00061"
try Troposphere $m "+ -37.2465) * 100.0" "+ -37.2465 + 4.605170185988092)"
try Troposphere $m "max(t, STEAM_START)" "t"
try Troposphere $m "611.73, 657.16" "611.213, 657.16"
try Troposphere $m "11744.90," "11744.80,"
try Troposphere $m "94301.00, 97759.00" "94301.00, 97795.00"
try Troposphere $m "(h - self.altitude), 5.225)" "(h - self.altitude), 5.255)"
try Troposphere $m "(16.5203 + 377600.0 / self.mean_temperature) * 287.0464 * self.vapor" "(16.5203 + 377600.0 / self.mean_temperature) * (287.0464 * self.vapor)"
try Troposphere $m "for i in 1..M {" "for i in 1..M - 1 {"
m=src/troposphere/tables.rs
try Troposphere $m "125.17, 0.0" "135.17, 0.0"
try Troposphere $m "-1.286e-06, -1.417e-07" "-1.386e-06, -1.417e-07"
try Troposphere $m "5.8e-09, -5.7e-09" "5.8e-09, -5.8e-09"
try Troposphere $m "1e-10, 2e-10" "2e-10, 2e-10"
try Troposphere $m "16.257, 0.0" "17.257, 0.0"
try Troposphere $m "-3.1418e-05, 2.2131e-05" "-3.2418e-05, 2.2131e-05"
try Troposphere $m "2.6421e-10, -4.6452e-09" "2.6421e-10, -4.7452e-09"
try Troposphere $m "2.6421e-10, -4.6452e-09" "2.7421e-10, -4.6452e-09"
try Troposphere $m "0.00271285863109945, -1.39197786008938e-06" "0.00281285863109945, -1.39197786008938e-06"
try Troposphere $m "6.38137197198254e-06, 4.62426300749908e-06" "6.48137197198254e-06, 4.62426300749908e-06"
try Troposphere $m "1.58443229778573e-18, 8.22141904662969e-17" "1.58443229778573e-18, 8.32141904662969e-17"
try Troposphere $m "1.68028711767211e-20, 1.81223858251981e-19" "1.78028711767211e-20, 1.81223858251981e-19"
try Troposphere $m "4.10287131339291e-17, -6.72171711728514e-17" "4.10287131339291e-17, -6.82171711728514e-17"
try Troposphere $m "-7.65153491125819e-21, -5.62131270981041e-18" "-7.75153491125819e-21, -5.62131270981041e-18"
m=src/troposphere/gpt.rs
try Troposphere $m "nodes[k] = Some(e); }" "if nodes[k].is_none() { nodes[k] = Some(e); } }"
m=src/troposphere/vienna.rs
try Troposphere $m 'if nodes.len() > size {' 'if false {'
m=src/troposphere/weather.rs
try Troposphere $m "if t.value() > STEAM_END { return T::from(f64::NAN); }" ""
m=src/tides/waves.rs
try Tides $m "is_some_and(|&a| a > 0.0)" "is_none_or(|&a| a > 0.0)"
try Tides $m "while 4 * self.waves.len() > 3 * buckets" "while 4 * self.waves.len() >= 3 * buckets"
m=src/tides/ocean.rs
try Tides $m "digit(5) + 5);" "digit(5) + 4);"
try Tides $m "[tau, -p, -ps, f, -h - ps, f - n]" "[tau, -p, ps, f, -h - ps, f - n]"
try Tides $m "f - n].map" "f + n].map"
try Tides $m "s_plus - s_minus, s_plus + s_minus, -(c_plus - c_minus)]" "s_plus - s_minus, s_plus + s_minus, c_plus - c_minus]"
try Tides $m "if *start + *len == i => *len += 1" "if *start + *len >= i.saturating_sub(1) => *len += 1"
try Tides $m "fold(0.0, |s, (m, a)| s + m * a)" "rev().fold(0.0, |s, (m, a)| s + m * a)"
try Tides $m "o[0] += t[0] * cos + t[2] * sin;" "o[0] += t[0] * cos; o[0] += t[2] * sin;"
try Tides $m "o[1] += t[1] * cos + t[3] * sin;" "o[1] = o[1] + t[1] * cos + t[3] * sin;"
try Tides $m "(m1 - 0.01724 * m2) / ARC_SECOND" "(m1 + 0.01724 * m2) / ARC_SECOND"
try Tides $m "-1.7232e-10 * (m2 - 0.03365 * m1) / ARC_SECOND" "-1.7232e-10 / ARC_SECOND * (m2 - 0.03365 * m1)"
m=src/tides/waves.rs
try Tides $m "1.0e-11 * v))" "v / 1.0e11))"
try Tides $m "4.0 * PI * 6.67428e-11 * 1025.0 / 9.7803278" "4.0 * PI * 6.67428e-11 * (1025.0 / 9.7803278)"
try Tides $m "0 => if up { PI } else { 0.0 }," "0 => if up { 0.0 } else { PI },"
try Tides $m "1 => if up { 0.5 * PI } else { -0.5 * PI }," "1 => if up { -0.5 * PI } else { 0.5 * PI },"
try Tides $m "WATER * factor * (0.01 * plus)" "WATER * factor * 0.01 * plus"
try Tides $m "WATER * factor * (0.01 * minus)" "WATER * factor * 0.01 * minus"
try Tides $m "(n <= w.degree && m <= w.order)" "(n < w.degree && m <= w.order)"
try Tides $m "(w.doodson ^ w.doodson >> 16)" "w.doodson"
try Tides $m "if f.len() > 1 && doodson(f[1]).is_some() { f.remove(0); }" ""
m=src/tides/tables.rs
try Tides $m "(4, -1.1000000000000002E-12, 4.0E-13)" "(4, -1.2000000000000002E-12, 4.0E-13)"
try Tides $m "(6, -1.0E-13, 1.0E-13)" "(6, -1.1E-13, 1.0E-13)"
try Tides $m "(70, -1.0E-13, 0.0)" "(70, -1.1E-13, 0.0)"
try Tides $m "(44, 4.6E-12, 6.809999999999999E-11)" "(44, 4.7E-12, 6.809999999999999E-11)"
try Tides $m "(28, 0.0, -3.0E-13)" "(28, 0.0, -3.1E-13)"
try Tides $m "(28, 3.0E-13, 0.0)" "(28, 3.1E-13, 0.0)"
try Tides $m "0.3019, -0.0" "0.3119, -0.0"
try Tides $m "-8.0E-4], [0.30102" "-8.1E-4], [0.30102"
try Tides $m "-5.7E-4], [0.0" "-5.8E-4], [0.0"
try Tides $m "-0.3075, -0.195" "-0.3175, -0.195"
try Tides $m "-0.1032, -0.0892" "-0.1032, -0.0812"
try Tides $m "-0.196, -0.134" "-0.116, -0.134"
try Tides $m "-0.105, -0.0903" "-0.115, -0.0903"
try Tides $m "-4.20067548472E-9" "-4.30067548472E-9"
m=src/tides/waves.rs
try Tides $m "2 => if up { 0.0 } else { PI }," "2 => if up { 0.0 } else { -PI },"
try Tides $m "[plus * sin_p, plus * cos_p, 0.0, 0.0] } else" "[plus * sin_p, plus * cos_p, minus * sin_m, minus * cos_m] } else"
try Tides $m "replace('\\u{2212}', \"-\")" "replace('\\u{2212}', \"\")"
CASES=300
m=src/frames/tables.rs
try EarthFrames $m "(53, -4.84813681109536E-10, 0.0)" "(53, -4.94813681109536E-10, 0.0)"
try EarthFrames $m "(102, 0.0, 4.84813681109536E-10)" "(102, 0.0, 4.94813681109536E-10)"
try EarthFrames $m "(787, 3.878509448876288E-13, 1.939254724438144E-13)" "(787, 3.978509448876288E-13, 1.939254724438144E-13)"
try EarthFrames $m "(654, 7.757018897752576E-13, 0.0)" "(654, 7.857018897752576E-13, 0.0)"
try EarthFrames $m "(371, 0.0, -1.1635528346628863E-11)" "(371, 0.0, -1.2635528346628863E-11)"
try EarthFrames $m "(653, 0.0, -4.84813681109536E-13)" "(653, 0.0, -4.94813681109536E-13)"
try EarthFrames $m "(405, -2.181661564992912E-12, 0.0)" "(405, -2.281661564992912E-12, 0.0)"
try EarthFrames $m "(607, 6.1086523819801535E-12, 4.84813681109536E-14)" "(607, 6.2086523819801535E-12, 4.84813681109536E-14)"
try EarthFrames $m "(330, -1.939254724438144E-12, 0.0), (331, 7.2722052166430406E-12, 0.0), (332, 8.241832578862112E-12, 0.0)" "(330, -1.939254724438144E-12, 0.0), (331, 7.2722052166430406E-12, 0.0), (332, 8.341832578862112E-12, 0.0)"
try EarthFrames $m "(662, 0.0, -4.84813681109536E-13)" "(662, 0.0, -4.94813681109536E-13)"
try EarthFrames $m "(919, -4.84813681109536E-13, 0.0), (920, -1.454441043328608E-12, 0.0), (921, 6.302577854423968E-12, 0.0)" "(919, -4.94813681109536E-13, 0.0), (920, -1.454441043328608E-12, 0.0), (921, 6.302577854423968E-12, 0.0)"
try EarthFrames $m "(1331, 9.69627362219072E-13, 1.454441043328608E-12)" "(1331, 9.79627362219072E-13, 1.454441043328608E-12)"
try EarthFrames $m "(659, -1.939254724438144E-12, 0.0), (661, 5.817764173314432E-12, 0.0), (662, 2.2786243012148193E-11, 0.0), (663, 1.939254724438144E-12, 0.0)" "(659, -1.939254724438144E-12, 0.0), (661, 5.817764173314432E-12, 0.0), (662, 2.2786243012148193E-11, 0.0), (663, 1.039254724438144E-12, 0.0)"
try EarthFrames $m "(1302, 2.908882086657216E-12, 2.2786243012148193E-11), (1303, 0.0, 1.454441043328608E-12)" "(1302, 2.908882086657216E-12, 2.2786243012148193E-11), (1303, 0.0, 1.554441043328608E-12)"
try EarthFrames $m "(1332, -4.84813681109536E-13, 2.42406840554768E-13)" "(1332, -4.94813681109536E-13, 2.42406840554768E-13)"
try EarthFrames $m "(667, -4.84813681109536E-13, 0.0)" "(667, -4.94813681109536E-13, 0.0)"
try EarthFrames $m "(614, -6.1086523819801535E-12, -4.84813681109536E-14)" "(614, -6.2086523819801535E-12, -4.84813681109536E-14)"
try EarthFrames $m "(4, 2.9088820866572162E-11, 1.2605155708847936E-10)" "(4, 2.0088820866572162E-11, 1.2605155708847936E-10)"
try EarthFrames $m "(7, -1.6170000000000003E-5, -7.2E-6)" "(7, -1.7170000000000003E-5, -7.2E-6)"
try EarthFrames $m "(2, 9.69627362219072E-13, 1.939254724438144E-12)" "(2, 9.79627362219072E-13, 1.939254724438144E-12)"
try EarthFrames $m "(35, -1.939254724438144E-12, -5.817764173314431E-12)" "(35, -1.039254724438144E-12, -5.817764173314431E-12)"
try EarthFrames $m "(70, -7.4E-7, -2.1999999999999998E-7)" "(70, -7.5E-7, -2.1999999999999998E-7)"
m=src/frames/series.rs
try EarthFrames $m "(787, 3.878509448876288E-13, 1.939254724438144E-13)" "(787, 3.978509448876288E-13, 1.939254724438144E-13)"
try EarthFrames $m "(653, 0.0, -4.84813681109536E-13)" "(653, 0.0, -4.94813681109536E-13)"
try EarthFrames $m "(405, -2.181661564992912E-12, 0.0)" "(405, -2.281661564992912E-12, 0.0)"
try EarthFrames $m "(46, -9.69627362219072E-14, -1.8422919882162368E-12)" "(46, -9.79627362219072E-14, -1.8422919882162368E-12)"
try EarthFrames $m "(70, 1.667759063016804E-11, 2.0507618710933374E-11)" "(70, 1.767759063016804E-11, 2.0507618710933374E-11)"
try EarthFrames $m "(35, 1.4099999999999998E-7, 5.8E-8)" "(35, 1.5099999999999998E-7, 5.8E-8)"
try EarthFrames $m "(105, -1.939254724438144E-9, 0.0)" "(105, -1.039254724438144E-9, 0.0)"
try EarthFrames $m "(5, 0.0, -4.84813681109536E-10)" "(5, 0.0, -4.94813681109536E-10)"
CASES=NRLMSISE
m=src/atmosphere/msis.rs
try Atmosphere $m "if e > 70.0 { 1.0 }" "if e > 30.0 { 1.0 }"
try Atmosphere $m "if y < -10.0 { dd }" "if y < -9.0 { dd }"
try Atmosphere $m "2.0 * g_lat / (3.085462e-6 + 2.27e-9 * c2) * 1.0e-5" "2.0e-5 * g_lat / (3.085462e-6 + 2.27e-9 * c2)"
try Atmosphere $m "+ p[20] * df * df + p[21] * dfa + p[29] * dfa * dfa;" "+ p[20] * (df * df) + p[21] * dfa + p[29] * dfa * dfa;"
try Atmosphere $m "p[47] * dfa + p[19] * df + p[20] * df * df" "p[49] * dfa + p[19] * df + p[20] * df * df"
try Atmosphere $m "(p[94] * l[3][4] + p[48] * l[3][6]) * daily" "(p[93] * l[3][4] + p[48] * l[3][6]) * daily"
try Atmosphere $m "p[83] * l[0][1] + p[84] * l[0][3] + p[85] * l[0][5]" "p[83] * l[0][1] + p[84] * l[0][3]"
try Atmosphere $m "t12 * (east * on(13)), t13 * on(14)]" "t13 * on(14), t12 * (east * on(13))]"
try Atmosphere $m "p[14] * l[0][3] + p[59] * l[0][5];" "p[14] * l[0][3];"
try Atmosphere $m "self.magnetic * (p[32] + p[45] * l[0][2] * cross(2))" "self.magnetic * p[32]"
try Atmosphere $m "+ p[83] * cross(3) * c + p[87] * cross(4) * d)" "+ (p[83] * cross(3) * c + p[87] * cross(4) * d))"
try Atmosphere $m "p[77] * l[1][1] + p[78] * l[1][3] + p[79] * l[1][5]) * sl" "p[77] * l[1][1] + p[78] * l[1][3]) * sl"
try Atmosphere $m "if alt < 300.0 {" "if alt < 290.0 {"
try Atmosphere $m "gradient *= tn1[4] * tn1[4] / (r * r);" "gradient *= (tn1[4] / r) * (tn1[4] / r);"
try Atmosphere $m "if alt > ZN1[0] { t_inf *= 1.0 + on(16) * self.globe(0); }" "t_inf *= 1.0 + on(16) * self.globe(0);"
try Atmosphere $m "if mixed && alt <= 160.0 {" "if mixed && alt <= 150.0 {"
try Atmosphere $m "gas(self, 0, 0, 4.0, -0.38, 200.0)" "gas(self, 0, 0, 4.0, -0.38, 210.0)"
try Atmosphere $m "gas(self, 7, 6, 14.0, 0.0, 450.0)" "gas(self, 7, 6, 14.0, 0.0, 440.0)"
try Atmosphere $m "PDL[0][23] * (self.activity.mean_flux" "PDL[0][23] * (self.activity.flux"
try Atmosphere $m "if ground < ZN2[0] { return" "if ground < 72.0 { return"
try Atmosphere $m "exp((zmho - alt) / zsht) - 1.0" "exp((zmho - alt) / zsht)"
try Atmosphere $m "+ AMU * 16.0 * (hot * 1.0e6)" "+ AMU * 16.0 * hot * 1.0e6"
try Atmosphere $m "slope(9, 8, tn2[3]" "slope(9, 7, tn2[3]"
try Atmosphere $m "if alt <= ZN3[0] {" "if alt <= 32.0 {"
try Atmosphere $m "if alt > ZMIX { 1.0" "if alt > 63.0 { 1.0"
try Atmosphere $m "(xx - self.x[lo]) / h);
            let (a2, b2)" "1.0 - (self.x[hi] - xx) / h);
            let (a2, b2)"
try Atmosphere $m "if self.day == day && !self.wide.is_empty()" "if !self.wide.is_empty() && self.day == day - day % 2"
CASES=
m=src/atmosphere/mod.rs
try Atmosphere $m "Some((day, midnight)) if day == now.date => midnight" "Some((day, midnight)) if day.year == now.date.year => midnight"
try Atmosphere $m "24.0 * (solar_time / 24.0).floor()" "24.0 * (solar_time / 24.0).trunc()"
CASES=NRLMSISE
m=src/atmosphere/weather.rs
try Atmosphere $m "ap: number(79, 82)?" "ap: number(80, 82)?"
CASES=
try AirDensity $m "0.1 * number(43, 46)? / 8.0" "number(43, 46)? / 80.0"
CASES=NRLMSISE
try Atmosphere $m "if date > self.last_predicted { self.interp" "if date >= self.last_observed { self.interp"
CASES=
try AirDensity $m "(self.days.partition_point(|d| d.date <= date) - 1).min(last - 1)" "self.days.partition_point(|d| d.date < date).max(1) - 1"
CASES=NRLMSISE
try Atmosphere $m '("BEGIN MONTHLY_FIT", &mut *predicted)' '("BEGIN MONTHLY_PREDICTED", &mut *predicted)'
CASES=Harris
m=src/atmosphere/harris_priester.rs
try Atmosphere $m "earth.radius * ((1.0 - e2) / (1.0 - e2 * (1.0 - sl * sl))).sqrt()" "earth.radius * (1.0 - e2).sqrt() / (1.0 - e2 * (1.0 - sl * sl)).sqrt()"
try Atmosphere $m "partition_point(|row| altitude > row[0])" "partition_point(|row| altitude >= row[0] - 1000.0)"
try Atmosphere $m "half2 * pow(half, exponent - 2.0)" "pow(half, *&exponent)"
try Atmosphere $m "altitude > ALT_RHO[ALT_RHO.len() - 1][0]" "altitude > 999000.0"
CASES="JB2006 JB2008"
m=src/atmosphere/jacchia_bowman.rs
try AirDensity $m "if !(at.altitude >= 90000.0)" "if !(at.altitude > 90000.0)"
try AirDensity $m "if km >= 105.0 { &*LOWEST }" "if km >= 104.0 { &*LOWEST }"
try AirDensity $m "if km <= 105.0 { ln[5] = ln[4] - 25.0; }" "if km < 105.0 { ln[5] = ln[4] - 25.0; }"
try AirDensity $m "if km > 500.0 { 0.075 } else { 0.025 }" "0.025"
try AirDensity $m "if k == 4 { 1.0 + -0.38 }" "if k == 5 { 1.0 + -0.38 }"
try AirDensity $m "if z < 2000.0 { version" "if z < 2100.0 { version"
try AirDensity $m "java_min(1.0, pow(i.f10b / 240.0, 0.25))" "pow(i.f10b / 240.0, 0.25)"
try AirDensity $m "-0.614176e-05, 0.343423e-05]" "-0.614176e-05, 0.343432e-05]"
try AirDensity $m "-0.3418e-02, -0.1252e-02]" "-0.3418e-02, -0.1253e-02]"
try AirDensity $m "-0.237509e-04, 0.260759e-04]" "-0.237509e-04, 0.260795e-04]"
try AirDensity $m "let size = F[0] + F[1] * f + F[2] * f * h + F[3] * f * h * h" "let size = F[0] + F[1] * f + F[2] * f * h + F[3] * f * (h * h)"
try AirDensity $m "java_max(1.0e-6, size) * g
            }
            Self::Jb2008" "size * g
            }
            Self::Jb2008"
try AirDensity $m "self.excess = (sum - self.sum) - t;" "self.excess = 0.0 * t;"
try AirDensity $m "Self::between(before.end, before.last, to, step, false)" "Self::between(before.end, before.end, to, step, false)"
try AirDensity $m "if t >= 24.0 { t - 24.0 } else if t < 0.0 { t + 24.0 }" "if t > 24.0 { t - 24.0 } else if t < 0.0 { 24.0 }"
try AirDensity $m "(day / 365).min(3)" "day / 365"
try AirDensity $m "if km >= 1500.0 {" "if km >= 1501.0 {"
try AirDensity $m "if km < 1000.0 { return 1.0; }" "if km < 1001.0 { return 1.0; }"
try AirDensity $m "(120.0..=800.0).contains(&km)" "(120.0..=790.0).contains(&km)"
try AirDensity $m "0.127093998e+02, -0.212825156e+02, 0.275555432e+01];" "0.127093998e+02, -0.212825156e+02, 0.275555423e+01];"
try AirDensity $m "0.996703815e+03, 0.361416936e+02]" "0.996703815e+03, 0.361416963e+02]"
try AirDensity $m "} else if km <= 300.0 {" "} else if km <= 301.0 {"
try AirDensity $m "[1.422222222222222, 0.533333333333333, 1.422222222222222, 0.311111111111111]" "[1.422222222222222, 0.533333333333333, 1.422222222222222, 0.3111111111111111]"
CASES=DTM2000
m=src/atmosphere/dtm2000.rs
try AirDensity $m "59..=99 => 2.0 * *v * ((day - 59) as f64 / 40.0) - *v" "59..=99 => 2.0 * *v * (day - 59) as f64 / 40.0 - *v"
try AirDensity $m "244..=284 => *v - 2.0 * *v * ((day - 244) as f64 / 40.0)" "244..=284 => *v - 2.0 * *v * ((day - 243) as f64 / 40.0)"
try AirDensity $m "for k in [74, 77, 78, 88, 89, 90, 91]" "for k in [74, 77, 78, 88, 89, 90, 91, 92]"
try AirDensity $m "if !(at.altitude >= 120000.0)" "if !(at.altitude > 120000.0)"
try AirDensity $m "[1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0]" "[1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0]"
try AirDensity $m "2.75 * c * p52 - 1.75 * p42" "2.75 * c * p52 - 1.75 * p42 * (1.0 + 2e-16)"
try AirDensity $m "92 p62 * c2h, 93 p62 * s2h" "92 p62 * c2h"
try AirDensity $m "let (c3h, s3h) = (c2h * ch - s2h * sh, s2h * ch + c2h * sh);" "let (c3h, s3h) = (c2h * ch - s2h * sh, s2h * ch + sh * c2h * (1.0 + 2e-16));"
CASES=files
m=src/atmosphere/solar.rs
try AirDensity $m "one(3), m10: two(4)" "one(3), m10: one(4)"
try AirDensity $m "y10b: five(7)" "y10b: two(7)"
try AirDensity $m 'if next == 0 || date.chronological() > table[table.len() - 1].0.chronological()' 'if next == 0'
CASES=NRLMSISE
m=src/atmosphere/tables.rs
try Atmosphere $m "0.986573, 0.0162228" "0.996573, 0.0162228"
try Atmosphere $m "-5.53887e-06, 0.0029781" "-5.63887e-06, 0.0029781"
try Atmosphere $m "30254.3, 0.0" "31254.3, 0.0"
try Atmosphere $m "1.16112, 0.0" "1.26112, 0.0"
try Atmosphere $m "1.26376, -0.214304" "1.36376, -0.214304"
try Atmosphere $m "-0.0945934, 0.0" "-0.0955934, 0.0"
try Atmosphere $m "1.48998e-06, 0.00108629" "1.58998e-06, 0.00108629"
try Atmosphere $m "-0.74623, 0.949154" "-0.74623, 0.959154"
try Atmosphere $m "1.2884, 0.0310302" "1.3884, 0.0310302"
try Atmosphere $m "-2.0, 0.0" "-2.1, 0.0"
try Atmosphere $m "0.0, 4000.0" "0.0, 4100.0"
try Atmosphere $m "-5.61425e-06, 1.04445" "-5.71425e-06, 1.04445"
try Atmosphere $m "0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 654.251" "0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 654.251"
try Atmosphere $m "-4.79163e-06, 1.22464" "-4.89163e-06, 1.22464"
try Atmosphere $m "2.5, 0.0" "2.6, 0.0"
CASES=DTM2000
m=src/atmosphere/dtm_tables.rs
try AirDensity $m "-0.038075, 0.0" "-0.039075, 0.0"
try AirDensity $m "-1.19302e-06, 0.0" "-1.29302e-06, 0.0"
try AirDensity $m "-7.98999e-06, 0.00357" "-7.18999e-06, 0.00357"
try AirDensity $m "13.8, 1.0" "14.8, 1.0"
CASES=NRLMSISE
m=src/atmosphere/weather.rs
try Atmosphere $m "date.shifted(-DAY), |d| d.flux" "date.shifted(-DAY * 1.00001), |d| d.flux"
CASES=files
try AirDensity $m "/ 3600.0 / 3.0) as usize).min(7)" "/ 3600.0 / 3.0) as usize) % 8"
try AirDensity $m "let kp3 = if date > self.last_observed" "let kp3 = if date >= self.last_observed"
m=src/atmosphere/solar.rs
try AirDensity $m "let whole = day as i32;" "let whole = day.round() as i32;"
try AirDensity $m '.shifted((day - whole as f64) * DAY)' ''
try AirDensity $m "fluxes.dedup_by_key(|f| f.0);" "fluxes.reverse(); fluxes.dedup_by_key(|f| f.0); fluxes.reverse();"
CASES=Harris
m=src/atmosphere/tables.rs
try Atmosphere $m "420000.0, 1.558e-12" "430000.0, 1.558e-12"
try Atmosphere $m "1.15e-15, 1.81e-14" "1.15e-15, 1.91e-14"
try Atmosphere $m "4.974e-07, 4.974e-07" "4.174e-07, 4.974e-07"
CASES=DTM2000
m=src/atmosphere/dtm_tables.rs
try AirDensity $m "0.000185811, 0.0, 0.0, 0.0" "0.000185911, 0.0, 0.0, 0.0"
try AirDensity $m "-0.000849064, 0.0, 0.0, 0.0" "-0.000849164, 0.0, 0.0, 0.0"
try AirDensity $m "0.00122517, 0.0, 0.0, 0.0" "0.00122527, 0.0, 0.0, 0.0"
try AirDensity $m "0.00527699, 0.0, 0.0, 0.0, 0.0" "0.00527709, 0.0, 0.0, 0.0, 0.0"
m=src/atmosphere/dtm2000.rs
try AirDensity $m "..59 | 285.. => -*v" "..62 | 285.. => -*v"
CASES=
m=src/ionosphere/nequick.rs
try Ionosphere $m "if x > 80.0 { 5.5406E34 }" "if x > 80.0 { 5.5406E33 }"
try Ionosphere $m "x < -80.0 { 1.8049E-35 }" "x < -80.0 { 0.0 }"
try Ionosphere $m "(a * e + b) / (e + 1.0)" "a * (e / (e + 1.0)) + b / (e + 1.0)"
try Ionosphere $m "(linear_combination([s0, c0], [c, s]), linear_combination([c0, -s0], [c, s]))" "(s0 * c + c0 * s, linear_combination([c0, -s0], [c, s]))"
try Ionosphere $m "sums[i] += (low * row[0][i] + high * row[1][i]) * turn;" "sums[i] += low * row[0][i] * turn + high * row[1][i] * turn;"
try Ionosphere $m "let high = sunspots * 0.01;" "let high = sunspots / 100.0;"
try Ionosphere $m "sum += m * cos * k[0];" "sum += m * (cos * k[0]);"
try Ionosphere $m "&[12, 12, 9, 5, 2, 1, 1, 1, 1], sine" "&[12, 12, 9, 5, 2, 1, 1, 1], sine"
try Ionosphere $m "&[7, 8, 6, 3, 2, 1, 1], sine" "&[7, 8, 6, 3, 2, 1], sine"
try Ionosphere $m "zenith - 86.23292796211615" "zenith - 86.2329279621161"
try Ionosphere $m "3 | 4 | 9 | 10 => 0.0" "3 | 4 | 5 | 9 | 10 => 0.0"
try Ionosphere $m "ratio - 1.75);" "ratio - 1.7500000001);"
try Ionosphere $m "if fo_e >= 1e-30 { 0.253" "if fo_e >= 0.71 { 0.253"
try Ionosphere $m "for _ in 0..5 {" "for _ in 0..6 {"
try Ionosphere $m "join(e, 0.05, 60.0, e - 0.005)" "join(e, 0.05, 60.0, e - 0.05)"
try Ionosphere $m "if h > self.hm_f1 { self.b1_top }" "if h >= self.hm_f1 + 0.01 { self.b1_top }"
try Ionosphere $m "if a == [0.0; 3] { 63.7 } else { (a[0]" "if a[1..] == [0.0; 2] { 63.7 } else { (a[0]"
try Ionosphere $m ".clamp(0.0, 400.0)" ".clamp(0.0, 500.0)"
try Ionosphere $m "if h <= profile.hm_f2 { self.bottom" "if h < profile.hm_f2 - 0.05 { self.bottom"
try Ionosphere $m "if galileo && h < 100.0 { 100.0 }" "if h < 100.0 { 100.0 }"
try Ionosphere $m "x = x * (5.0 + 90.0 - h) / 5.0;" "x *= (5.0 + 90.0 - h) / 5.0;"
try Ionosphere $m "if x.abs() > 25.0 { continue; }" "if x.abs() > 24.0 { continue; }"
try Ionosphere $m "1.0 - bc * z - clip_exp(-z)" "1.0 - (bc * z + clip_exp(-z))"
try Ionosphere $m "(4..10).contains(&month)" "(4..11).contains(&month)"
try Ionosphere $m "0.00257 * p.sunspots + 3.22" "0.00256 * p.sunspots + 3.22"
try Ionosphere $m "0.041163 * x - 0.183981" "0.041163 * x - 0.183891"
try Ionosphere $m "if x < 1.0 { return -90.0; }" "if x < 1.01 { return -90.0; }"
try Ionosphere $m "if x >= rows + 1.0 { return 90.0; }" "if x > rows + 0.99 { return 90.0; }"
try Ionosphere $m "if ray.receiver < 1.0e6 { 0.001 }" "if ray.receiver < 1.1e6 { 0.001 }"
try Ionosphere $m "(true, false, _) | (false, _, false) => piece(1.0e-3" "(true, false, _) | (false, _, false) => piece(1.0e-2"
try Ionosphere $m "piece(1.0e-3, ray.s1, at(1.0e6)) + piece(1.0e-2, at(1.0e6), ray.s2)" "piece(1.0e-3, ray.s1, at(1.0e6)) + piece(1.0e-3, at(1.0e6), ray.s2)"
try Ionosphere $m "piece(1.0e-3, at(2.0e6), ray.s2)," "piece(1.0e-2, at(2.0e6), ray.s2),"
try Ionosphere $m "0 => 180, 182 => 2, j => j" "0 => 180, 182 => 1, j => j"
try Ionosphere $m "0 => 180, 182 => 2" "0 => 181, 182 => 2"
try Ionosphere $m "182 => MODIP_ITU[179][across(j)]" "182 => MODIP_ITU[179][across(j) + 1]"
try Ionosphere $m "if x < 5e-11 { return z[1]; }" ""
try Ionosphere $m "(atan2(u, v).copysign(receiver.latitude), satellite.longitude + PI)" "(atan2(u, v), satellite.longitude + PI)"
try Ionosphere $m "if self.perigee < 1.0 { return" "if self.perigee < 0.0 { return"
m=src/ionosphere/tables.rs
try Ionosphere $m "5.2396593, 0.933254" "5.3396593, 0.933254"
try Ionosphere $m "4.7669554, -0.99394906" "4.8669554, -0.99394906"
try Ionosphere $m "0.010507871, 0.0056073926" "0.010507871, 0.0057073926"
try Ionosphere $m "-3.0359661e-06, -0.008732155" "-3.1359661e-06, -0.008732155"
try Ionosphere $m "3.0831585, 0.46192217" "3.1831585, 0.46192217"
try Ionosphere $m "2.7496719, -0.5117268" "2.8496719, -0.5117268"
try Ionosphere $m "-0.0022883762, -0.0045773275" "-0.0022883762, -0.0046773275"
try Ionosphere $m "-1.4578773e-06, 0.012448851" "-1.5578773e-06, 0.012448851"
try Ionosphere $m "-7637, -7634, -7630, -7625, -7655, -7647, -7675, -7665, -7690, -7679, -7704, -7727, -7719, -7744, -7737, -7733, -7730, -7730, -7731, -7734, -7740, -7713" "-7737, -7634, -7630, -7625, -7655, -7647, -7675, -7665, -7690, -7679, -7704, -7727, -7719, -7744, -7737, -7733, -7730, -7730, -7731, -7734, -7740, -7713"
try Ionosphere $m "-9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000" "-9100, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000, -9000"
try Ionosphere $m "-2825, -2581, -2345, -2073" "-2825, -2581, -2445, -2073"
try Ionosphere $m "7915, 7915, 7915, 7917, 7919, 7922, 7925, 7929, 7931, 7928, 7923, 7918, 7912, 7906, 7901, 7896, 7892, 7888, 7885, 7883, 7882, 7882" "7915, 7915, 7915, 7917, 7919, 7922, 7925, 7929, 7931, 7928, 7923, 7918, 7912, 7906, 7901, 7896, 7892, 7888, 7885, 7883, 7882, 7982"
try Ionosphere $m "-2, -899" "-3, -899"
try Ionosphere $m "-8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999" "-8199, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999, -8999"
try Ionosphere $m "384, 207" "394, 207"
try Ionosphere $m "2, -170, -346" "3, -170, -346"
m=src/ionosphere/nequick.rs
try Ionosphere $m "if fo_f1 < 0.5 { return" "if fo_f1 < 0.51 { return"
try Ionosphere $m "max(b1_bottom, 7.0)" "max(b1_bottom, 25.0)"
try Ionosphere $m "join(b, 0.85 * b, 60.0, 0.85 * fo_f2 - b)" "join(b, 0.85 * b, 60.0, 0.86 * fo_f2 - b)"
try Ionosphere $m "1.4 * fo_e, 0.0, 1000.0, fo_e - 2.0" "1.4 * fo_e, 0.0, 1000.0, fo_e - 2.0001"
try Ionosphere $m "if e > 1.0e11 { 4.0 * p.nm_f2 / e }" "if e > 1.0e12 { 4.0 * p.nm_f2 / e }"
try Ionosphere $m "if n > 8 << 19 { return f64::NAN; }" "if n > 8 << 5 { return f64::NAN; }"
try Ionosphere $m "piece(1.0e-2, at(1.0e6), at(2.0e6))" "piece(1.0e-6, at(1.0e6), at(2.0e6))"
try Ionosphere $m "while n <= 1024 {" "while n <= 64 {"
try Ionosphere $m "if (a - b).abs() <= (a * eps).abs()" "if (a - b).abs() <= (b * eps).abs()"
try Ionosphere $m "let longitude = if c < SMALL { 0.0 }" "let longitude = if c < 0.0 { 0.0 }"
try Ionosphere $m "if polar(latitude) || vertical || s_psi.abs() < SMALL" "if polar(latitude) || vertical"
try Ionosphere $m "if polar(latitude) || vertical || s_psi" "if vertical || s_psi"
CASES=300
m=src/frames/tables.rs
try EarthFrames $m "(0, &[-3.318219217582277E-5," "(0, &[-3.318229217582277E-5,"
m=src/frames/series.rs
try EarthFrames $m "(0, &[-3.318219217582277E-5," "(0, &[-3.318229217582277E-5,"
CASES=files
m=src/atmosphere/weather.rs
try AirDensity $m "+ (utc.offset_from_tai(date) - utc.offset_from_tai(day.date))" ""
CASES=
m=src/tides/tables.rs
try Tides $m "-0.00656, -0.00654" "-0.00656, -0.00664"
m=src/sp3.rs
try Sp3 $m "const NO_CLOCK: f64 = 999999.999999;" "const NO_CLOCK: f64 = 999999.99999;"
try Sp3 $m "if line.trim_end_matches(blank).len() <= 46 { NO_CLOCK }" "if line.trim_end_matches(blank).len() <= 46 { 0.0 }"
try Sp3 $m "(clock - NO_CLOCK).abs() < 1.0e-6 { f64::NAN }" "(clock - NO_CLOCK).abs() < 1.0e-6 { clock }"
try Sp3 $m "number(18, 32)?" "number(18, 31)?"
try Sp3 $m "row(line, 1000.0, 1.0e-6)?" "row(line, 1000.0, 1.0000000000000002e-6)?"
try Sp3 $m "row(line, 0.1, CLOCK_RATE)?" "row(line, 0.1, 1.0e-12)?"
try Sp3 $m "row(line, 0.1, CLOCK_RATE)?" "row(line, 0.10000000000000002, CLOCK_RATE)?"
try Sp3 $m "sum::<f64>() > 0.0" "sum::<f64>() >= 0.0"
try Sp3 $m "sample.date.since(last.date) <= interval" "sample.date.since(last.date) < interval"
try Sp3 $m "sample.date.since(last.date) <= interval" "sample.date.since(last.date) <= f64::INFINITY"
try Sp3 $m "iter().rev().find(|r|" "iter().find(|r|"
try Sp3 $m "s.samples[r.start].date <= date" "s.samples[r.start].date < date"
try Sp3 $m "accuracies(line, &mut quality.accuracies[4..], how)?;" ""
try Sp3 $m "if line.len() < 69 {" "if line.len() < 70 {"
try Sp3 $m "if place.iter().all(" "if place.iter().any("
try Sp3 $m "text(70, 73)" "text(70, 72)"
try Sp3 $m "(75, b'P')" "(76, b'P')"
try Sp3 $m "(78, b'M'), (79, b'P')" "(78, b'P'), (79, b'P')"
try Sp3 $m '"TAI" => Shifted(Scale::Tai, 0),' '"TAI" => Shifted(Scale::Gps, 0),'
try Sp3 $m '"UTC" | "GMT" => Shifted(Scale::Utc(self.utc), 0)' '"UTC" | "GMT" => Shifted(Scale::Gps, 0)'
try Sp3 $m "\"QZS\" | \"IRN\" | \"LCL\"" "\"QZS\" | \"LCL\""
try Sp3 $m "if day == 0 { Date::from_j2000_day(Date::new(year, month, 1)?.j2000_day() - 1) }" "if day == 0 { Date::new(year, month, 1)? }"
try Sp3 src/time/calendar.rs "(0..62).contains(&second.seconds)" "(0..60).contains(&second.seconds)"
try Sp3 $m "TimeOffset::from_f64(second)" "TimeOffset::new(second as i64, 0)"
try Sp3 $m "TimeOffset::new(-self.1, 0)" "TimeOffset::new(self.1, 0)"
try Sp3 $m ".rounded_up(60, 8)" ".rounded_up(60, 6)"
try Sp3 $m "if minute > 59 { minute = 0;" "if minute > 60 { minute = 0;"
try Sp3 $m "if hour > 23 {" "if hour > 24 {"
try Sp3 $m "if x != 0.0 { *base = x; }" "*base = x;"
try Sp3 $m "line.get(9..12)?" "line.get(9..11)?"
try Sp3 $m "(Scale::Utc(self.utc), -10800)" "(Scale::Utc(self.utc), 10800)"
try Sp3 $m '"BDT" => Shifted(Scale::Beidou, 0),' '"BDT" => Shifted(Scale::Gps, 0),'
try Sp3 $m "\"GMRLESICJ\"" "\"GMRLESIC\""
try Sp3 $m "name.eq_ignore_ascii_case(\"ccc\")" "name == \"ccc\""
try Sp3 $m "Some(w.trim_end_matches('+').to_string())" "Some(w.to_string())"
try Sp3 $m "accuracies.len() as i64 >= self.most" "accuracies.len() as i64 + 1 >= self.most"
m=src/ionosphere/nequick.rs
try Ionosphere $m "while y < 1.0 { y += columns; }" "if y < 0.0 { y += columns; }"
try Ionosphere $m "(0.0, -1f64.copysign(latitude))" "(0.0, 1f64.copysign(latitude))"
try Ionosphere $m "if polar(receiver.latitude) {" "if false {"
try Ionosphere $m "40.3e16 / (frequency * frequency) * self" "40.3e16 / frequency / frequency * self"
m=src/gnss/orbit.rs
try Gnss $m "let mean_motion = (mu / a.abs()).sqrt() / a.abs();" "let mean_motion = (mu / (a.abs() * a.abs() * a.abs())).sqrt();"
try Gnss $m "let beta = e * (1.0 / ((-(e * e) + 1.0).sqrt() + 1.0));" "let beta = e / ((-(e * e) + 1.0).sqrt() + 1.0);"
try Gnss $m "let n = t * (dn_rate * 0.5) + dn + mean_motion;" "let n = t * (dn_rate * 0.5) + mean_motion + dn;"
try Gnss $m "let n = t * (dn_rate * 0.5) + dn + mean_motion;" "let n = t * dn_rate + dn + mean_motion;"
try Gnss $m "c2 * cos + s2 * sin" "s2 * sin + c2 * cos * 1.0000000000000002"
try Gnss $m "let r = (c * -e + 1.0) * (t * a_rate + a) + radius_wave;" "let r = (c * -e + 1.0) * a + radius_wave;"
try Gnss $m "(t * i_rate + i + i_wave)" "(t * i_rate + i_wave + i)"
try Gnss $m "(t * (node_rate - earth_rate) + (node - earth_rate * self.toe.seconds))" "(t * node_rate - t * earth_rate + (node - earth_rate * self.toe.seconds))"
try Gnss $m "lt(Lanes::splat(1.0 / 6.0))" "lt(Lanes::splat(1.0 / 6.1))"
try Gnss $m "m.value().abs().lt(Lanes::splat(f64::MIN_POSITIVE))" "m.value().lt(Lanes::splat(-2.0))"
try Gnss $m "x = if Lanes::splat(0.1).le(e1 + v * v / 6.0).all()" "x = if Lanes::splat(0.09).le(e1 + v * v / 6.0).all()"
try Gnss $m "let safe = e1 + v.0[i] * v.0[i] / 6.0 >= 0.1;" "let safe = true;"
try Gnss $m "for _ in 0..2 {" "for _ in 0..1 {"
try Gnss $m "(minus_e_sin(e, x) - m, half.square() * e * 2.0 + (-e + 1.0))" "(x - fdd - m, half.square() * e * 2.0 + (-e + 1.0))"
try Gnss $m "if sum.value().0[0].to_bits() == last.value().0[0].to_bits() { break; }" "if (sum.value().0[0] - last.value().0[0]).abs() < 1.0e-16 { break; }"
try Gnss $m "x + mean - m" "x + (mean - m)"
m=src/gnss/mod.rs
try Gnss $m "Self::Galileo => 4096.0" "Self::Galileo => 1024.0"
try Gnss $m "matches!(self, Self::Galileo | Self::Beidou) { 3.986004418e14 }" "matches!(self, Self::Galileo | Self::Beidou | Self::Navic) { 3.986004418e14 }"
try Gnss $m "self == Self::Beidou { 7.2921150e-5 }" "matches!(self, Self::Beidou | Self::Navic) { 7.2921150e-5 }"
try Gnss $m "while t > 0.5 * cycle" "while t >= 0.5 * cycle"
try Gnss $m "while t < -0.5 * cycle" "while t <= -0.5 * cycle"
try Gnss $m "[a0 + dt * (a1 + dt * a2)," "[dt * (a1 + dt * a2) + a0 * 1.0000000000000002,"
try Gnss $m "-2.0 * pv / (SPEED_OF_LIGHT * SPEED_OF_LIGHT)" "-2.0 * pv / SPEED_OF_LIGHT / SPEED_OF_LIGHT"
try Gnss $m "limited(a, 6378137.0, f64::INFINITY)" "limited(a, 0.0, f64::INFINITY)"
try Gnss $m "limited(i, 0.0, std::f64::consts::PI)" "i"
try Gnss $m "rest.strip_prefix(\"\\r\\n\").or_else(|| rest.get(1..))" "rest.get(1..)"
m=src/gnss/almanac.rs
try Gnss $m "const PI: f64 = 3.1415926535898;" "const PI: f64 = std::f64::consts::PI;"
try Gnss $m "PI * (0.30 + i)" "PI * 0.30 + PI * i"
try Gnss $m "limited_time(time), Calendar" "time, Calendar"
try Gnss $m "limited_time(values[3].unwrap_or(0.0))" "values[3].unwrap_or(0.0)"
try Gnss $m "trimmed(line).trim_end_matches(':').split(':')" "trimmed(line).split(':')"
try Gnss $m "trimmed(key).to_lowercase()" "trimmed(key).to_string()"
m=src/gnss/glonass.rs
try Gnss $m "const PI: f64 = 3.14159265358979;" "const PI: f64 = std::f64::consts::PI;"
try Gnss $m "0.7790572732640" "0.7790572732641"
try Gnss $m "days / 3155760000.0" "days / 36525.0"
try Gnss $m "if m.state[2] != [0.0; 3] {" "if m.state[2][0] != 0.0 {"
try Gnss $m "let cube = square.sqrt() * square;" "let cube = square.sqrt() * square * 1.0000000000000002;"
try Gnss $m "g * (d[k] / cube - u[k])" "g * d[k] / cube - g * u[k]"
try Gnss $m "0.0001801481 * t2" "0.0001801482 * t2"
try Gnss $m "0.0000362262 * t2" "0.0000362263 * t2"
try Gnss $m "0.0000079741 * t2" "0.0000079742 * t2"
try Gnss $m "0.0000026820 * t2" "0.0000026821 * t2"
try Gnss $m "sin_cos(0.0898041080)" "sin_cos(0.0898041081)"
try Gnss $m "on_ellipse(mean, 0.054900489)" "on_ellipse(mean, 0.0549004891)"
try Gnss $m "let g = MU * (1.0 / (r * r));" "let g = MU / (r * r);"
try Gnss $m "if k == 5 { 3.0 }" "if k == 4 { 3.0 }"
try Gnss $m "if past(h) { h = end; }" "if past(h) { h = end * 0.9999999; }"
try Gnss $m "(t - end).abs() < ulp" "(t - end).abs() <= ulp"
try Gnss $m "if past(t + h) { h = end - t; }" "if past(t + 0.999 * h) { h = end - t; }"
try Gnss src/propagation/ode.rs "1.0 / 6.0 * k0[j] + 1.0 / 3.0 * k1[j] + 1.0 / 3.0 * k2[j] + 1.0 / 6.0 * k3[j]" "1.0 / 6.0 * (k0[j] + 2.0 * k1[j] + 2.0 * k2[j] + k3[j])"
m=src/gnss/rinex.rs
try Gnss $m "Record::Glonass(m, d) => file.add_glonass(m, d)," "Record::Glonass(..) => {}"
try Gnss $m "State::Record(Record::Glonass(m, d), 3) => { self.file.add_glonass(m, d); self.start(&row)? }" "State::Record(Record::Glonass(..), 3) => self.start(&row)?,"
try Gnss $m "let shift = (family == Family::Glonass) as usize;" "let shift = 0;"
try Gnss $m "let scale = if shift == 1 { Scale::Utc(self.utc) } else { Scale::Gps };" "let scale = Scale::Gps;"
try Gnss $m "Family::Kepler(System::Beidou) => Scale::Beidou," "Family::Kepler(System::Beidou) => Scale::Gps,"
try Gnss $m "Family::Sbas if (self.version - 3.01).abs() < 0.005 => Scale::Utc(self.utc)," ""
try Gnss $m "a2 - (a2 / 86400.0) as i32 as f64 * 86400.0" "a2 - (a2 / 86400.0).round() * 86400.0"
try Gnss $m "matches!(system, System::Galileo | System::Beidou) { Message::Unnamed }" "matches!(system, System::Galileo | System::Beidou | System::Navic) { Message::Unnamed }"
try Gnss $m "let done = n == 4 || n == 3 && self.version < 3.045;" "let done = n == 4 || n == 3 && self.version < 3.035;"
try Gnss $m "2 => m.channel = f.real(4)? as i32" "2 => m.channel = f.real(4)?.abs() as i32"
try Gnss $m "if classic { b.issue = f.integer(1)?; } else { b.rates[0] = f.real(1)?; }" "b.issue = f.integer(1)?; if !classic { b.rates[0] = f.real(1)?; }"
try Gnss $m "b.health = if system == System::Galileo { second } else { rint(second) as i32 as f64 };" "b.health = second;"
try Gnss $m ".min(15)" ".min(14)"
try Gnss $m "b.delays = [third, fourth]; } else" "b.delays = [fourth, third]; } else"
try Gnss $m "if message == Cnv1 { 1 } else { 2 }" "if message == Cnv1 { 2 } else { 1 }"
try Gnss $m "if civil_beidou { b.issue = f.integer(4)?; }" "if message == Cnv1 { b.issue = f.integer(4)?; }"
try Gnss $m "9.65, 13.65, 24.00" "9.65, 13.65, 24.50"
try Gnss $m "3072.00, 6144.00, f64::NAN" "3072.00, 6144.00, 12288.00"
try Gnss $m "(v < 4 || h.leap_seconds[0] >= 0)" "(v < 4 || h.leap_seconds[0] > 0)"
m=src/sp3.rs
try Sp3 $m "if second >= 60.0 { second -= 60.0;" "if second > 60.0 { second -= 60.0;"
try Sp3 $m "0.01 * file.interval" "1.0 * file.interval"
CASES=almanacs
m=src/gnss/almanac.rs
try Gnss $m "root * root, e, i, perigee" "root * root, e, i.abs(), perigee"
try Gnss $m "s.strip_suffix('D').unwrap_or(s)" "s"
CASES=
m=src/gnss/orbit.rs
try Gnss $m "let left = m.value().lt(Lanes::splat(0.0));" "let left = m.value().lt(Lanes::splat(0.2));"
m=src/gnss/mod.rs
try Gnss $m "limited(i, 0.0, std::f64::consts::PI)" "limited(i, 0.0, 3.0)"
CASES=glonass
m=src/gnss/glonass.rs
try Gnss $m "(date.since(self.start) / 86400.0) as i32 + 1" "((date.since(self.start) - 1.0e-9) / 86400.0) as i32 + 1"
try Gnss $m "self.year = 1996 + (year - 1996) / 4 * 4;" "self.year = 1996 + (year - 1996).div_euclid(4) * 4;"
try Gnss $m "+ 7.03270726e-8 +" "+ 7.04270726e-8 +"
try Gnss $m "let g = mu * (inverse * inverse);" "let g = mu * (inverse * inverse) * 1.0000001;"
CASES=
m=src/sp3.rs
try Sp3 $m "epochs == 0 " "epochs == 0"
m=src/ionosphere/nequick.rs
try Ionosphere $m "min(s_rec * s_sat + c_rec * c_sat * cl, 1.0)" "(s_rec * s_sat + c_rec * c_sat * cl)"
CASES=200
m=src/gnss/rinex.rs
try RinexWriter $m "[\"WIDE\", \"JAPN\"]" "[\"JAPN\", \"WIDE\"]"
try RinexWriter $m "(Subject::NavicKlobuchar | Subject::NavicNeQuickN, 0) => x as i32 as f64," "(Subject::NavicKlobuchar, 0) => x as i32 as f64,"
try RinexWriter $m "(Gps | Qzss | Beidou, \"CNV2\") => Cnv2," "(Gps | Beidou, \"CNV2\") => Cnv2,"
try RinexWriter $m "(Gps | Qzss, \"CNAV\") => Cnav," "(Gps, \"CNAV\") => Cnav,"
m=src/gnss/navigation.rs
try RinexWriter $m "const ARC_SECOND: f64 = 4.84813681109536e-6;" "const ARC_SECOND: f64 = 4.848136811095360e-6 * 1.0000000000000002;"
try RinexWriter $m "6.494524834822102e-16" "6.494524834822103e-16"
try RinexWriter $m "5.6112694572862956e-11" "5.611269457286296e-11"
try RinexWriter $m "1.0 / (DAY * DAY)" "1.0 / DAY"
try RinexWriter $m "[TECU, TECU, 0.0, 0.0]" "[TECU, TECU, TECU, 0.0]"
try RinexWriter $m "&[[0.0, 1.0, 0.0, 0.0], SC, SC, [DEGREE; 4]]" "&[[0.0, 1.0, 0.0, 0.0], SC, SC, [1.0; 4]]"
try RinexWriter $m "\"UTCIRN\" { \"UTC(NPLI)\" }" "\"UTCIRN\" { \"UTC(NTSC)\" }"
try RinexWriter $m "\"UTC(CRL)\", \"UTC(NIST)\"" "\"UTC(NIST)\""
CASES=filled
m=src/gnss/rinex.rs
try Gnss $m "if year >= 80 { 1900 }" "if year > 80 { 1900 }"
try Gnss $m "let old = self.version < 3.0;" "let old = self.version <= 2.1;"
try Gnss $m "Family::Sbas if (self.version - 3.01).abs() < 0.005 =>" "Family::Sbas if self.version <= 3.02 =>"
try Gnss $m "limited(seconds, 0.0, WEEK)" "seconds"
try Gnss $m "a2 - (a2 / 86400.0) as i32 as f64 * 86400.0" "a2"
CASES=glonass
m=src/gnss/glonass.rs
try Gnss $m "-1.5 * J2 * g * ro * ro" "-1.50001 * J2 * g * ro * ro"
CASES=
m=src/gnss/orbit.rs
try Gnss $m "(1.0 / (d * (d + 1.0)))" "(1.0 / (d * (d + 1.0001)))"
CASES=filled
m=src/gnss/mod.rs
try Gnss $m '    if e >= 1.0 {' '    if e >= 0.9 {'
CASES=glonass
m=src/gnss/glonass.rs
try Gnss $m "t * 2.23603658710194e-2" "t * 2.33603658710194e-2"
CASES=600
m=src/gnss/rinex.rs
try RinexWriter $m "known(delay, 0.999999999999e9)" "known(delay, 0.99999999999e9)"
try RinexWriter $m "known(health, 15.0)" "known(health, 0.0)"
try RinexWriter $m "\"> EPH\" if line.len() <= 10 =>" "\"> EPH\" if line.len() < 10 =>"
CASES=almanacs
try Gnss $m "s.strip_suffix(['d', 'f', 'F'])" "s.strip_suffix(['d', 'f'])"
CASES="8 clocks"
m=src/gnss/clock.rs
try GnssFiles $m "2020, 2014, 2008, 2005, 2000, 1997" "2020, 2014, 2008, 2005, 2001, 1997"
try GnssFiles $m "if step > max_gap {" "if step >= max_gap {"
try GnssFiles $m "if step.is_nan() || step <= SAME_DATE {" "if step < 0.0 {"
try GnssFiles $m '[rate], [0.5 * acceleration]]' '[rate], [acceleration]]'
try GnssFiles $m "if self.newest() { 9 } else { 4 } }" "if self.newest() { 8 } else { 4 } }"
try GnssFiles $m "if version < 3.0 {" "if version < 2.0 {"
try GnssFiles $m "row.integer(0, 6)?,
            \"LEAP SECONDS GNSS\"" "row.integer(0, 5)?,
            \"LEAP SECONDS GNSS\""
try GnssFiles $m "if constraint.is_nan() { 0.0 } else { constraint }" "constraint"
try GnssFiles $m "mm(45)? as f64 * 0.001" "mm(45)? as f64 / 1000.0"
try GnssFiles $m "mm(33)? as f64 * 0.001" "mm(33)? as i32 as f64 * 0.001 * 1.0000000000000002"
try GnssFiles $m "if h.stations.iter().all(|s| s.name != station.name) { h.stations.push(station); }" "h.stations.push(station);"
try GnssFiles $m "if newest { 16 } else { 15 }" "15"
try GnssFiles $m "if self.newest() { (8, 14) } else { (7, 13) };" "if self.newest() { (8, 13) } else { (7, 13) };"
try GnssFiles $m "if self.newest() { (8, 14) } else { (7, 13) };" "(7, 13);"
try GnssFiles $m "if self.file.header.version < 3.02 { Some(FileScale::Gps) }" "if self.file.header.version < 3.0 { Some(FileScale::Gps) }"
try GnssFiles $m "if n > 6 {" "if n > 5 {"
try GnssFiles $m "let step = if self.newest() { 21 } else { 20 };" "let step = 20;"
try GnssFiles $m '.sort_by_key(|&i| file.lines[i as usize].date.chronological());' '.sort_by_key(|&i| file.lines[i as usize].start);'
try GnssFiles src/time/timeline.rs 'self.end(last) <= to' 'self.end(last) < to'
try GnssFiles src/time/timeline.rs 'self.spans.drain(self.at + 1..=last);' ''
try GnssFiles src/time/timeline.rs 'self.spans[self.at].0 == date { self.spans[self.at].1 = value; }' 'false { self.spans[self.at].1 = value; }'
try GnssFiles src/time/timeline.rs 'let next = (to, self.spans[last].1.clone());' 'let next = (to, value.clone());'
CASES="8 observations,clocks"
m=src/gnss/header.rs
try GnssFiles $m "match self.system { b'S' => 100, b'J' => 192, _ => 0 };" "match self.system { b'S' => 100, b'J' => 193, _ => 0 };"
try GnssFiles $m "let shift = match system { b'S' => 100, b'J' => 192, _ => 0 };" "let shift = match system { b'S' => 100, b'J' => 193, _ => 0 };"
try GnssFiles $m "8D:B08 " ""
try GnssFiles $m "\"UTC\" | \"GMT\" => Self::Utc(utc), \"LCL\" => Self::Gps" "\"UTC\" | \"GMT\" | \"LCL\" => Self::Utc(utc)"
CASES="8 combinations"
m=src/gnss/combination.rs
try GnssFiles $m "&v[..v.len().saturating_sub(1)]" "&v[..]"
try GnssFiles $m "v.iter().skip(1)" "v.iter()"
try GnssFiles $m "value * frequency / SPEED_OF_LIGHT" "value * (frequency / SPEED_OF_LIGHT)"
try GnssFiles $m "0.5 * (phase + range)" "0.5 * phase + 0.500000001 * range"
try GnssFiles $m "if r1.fract() > 0.0 || r2.fract() > 0.0 { 1 }" "if r1.fract() > 0.0 { 1 }"
try GnssFiles $m "linear_combination([r1, -r2], [r1, r2]) * (F0 / k as f64)" "(r1 * r1 - r2 * r2) * (F0 / k as f64)"
try GnssFiles $m "=> r1 * F0 - r2 * F0," "=> (r1 - r2) * F0,"
try GnssFiles $m "linear_combination([r1, r2], [x1, x2]) / (r1 + r2)" "(r1 * x1 + r2 * x2) / (r1 + r2)"
try GnssFiles $m "wide * (SPEED_OF_LIGHT / frequency) - narrow" "wide * SPEED_OF_LIGHT / frequency - narrow"
try GnssFiles $m "if apart(phases) - apart(ranges) >= 1.0e-4" "if apart(phases) - apart(ranges) >= 1.0e10"
try GnssFiles $m "\"R03\" => 117.5," "\"R03\" => 117.0,"
try GnssFiles $m "\"E08\" | \"C08\" | \"B08\" => 116.5," "\"E08\" => 116.5,"
CASES="8 clocks"
m=src/gnss/clock.rs
try GnssFiles $m "if year > 87 { 1900 }" "if year > 88 { 1900 }"
CASES="8 observations,clocks,combinations"
m=src/gnss/header.rs
try GnssFiles $m "1D:B1A,I01" "1D:B1A"
try GnssFiles $m "9X:I09" "9X:I05"
try GnssFiles $m "7P:B2B" "7P:B02"
try GnssFiles $m "D:R02\"" "D:R01\""
try GnssFiles $m "L1M:G02 " ""
try GnssFiles $m "[_, b'B' | b'C', b' '] => b'L'," "[_, b'B', b' '] => b'L',"
try GnssFiles $m "[_, _, b'R'] => b'M'," ""
try GnssFiles $m "date.minute as i64 - 180), 0)" "date.minute as i64 + 180), 0)"
try GnssFiles $m "Some(4 | 6)" "Some(4)"
try GnssFiles $m "second = TimeOffset::new(second as i64, 0);
        DateTime::check_time(hour, minute, second)?;
        let Some(date) = date else {" "second = 59 {"
try GnssFiles $m "\"QZS\" | \"IRN\" => Self::Gps, \"BDT\"" "\"QZS\" => Self::Gps, \"BDT\""
CASES="8 combinations,clocks,observations"
m=src/gnss/combination.rs
try GnssFiles $m "\"I09\" => 243.6," "\"I09\" => 243.5,"
try GnssFiles $m "\"R04\" => 156.5," "\"R04\" => 156.0,"
try GnssFiles $m "\"C07\" | \"B03\" | \"B3A\" => 124.0," "\"C07\" | \"B03\" => 124.0,"
CASES="8 clocks"
m=src/gnss/clock.rs
try GnssFiles $m "1990, 1989, 1988]" "1990, 1989, 1987]"
try GnssFiles $m "const SAME_DATE: f64 = 1.0e-6;" "const SAME_DATE: f64 = 1.0e-3;"
try GnssFiles $m "row.real(name + 36, 19)?" "row.real(name + 36, 18)?"
try GnssFiles $m "if start >= end {" "if start > end {"
try GnssFiles $m "self.file.header.version >= 3.04 }" "self.file.header.version >= 3.02 }"
try GnssFiles $m "let rows = if rate.is_nan() { 1 }" "let rows = if rate.is_nan() || rate == 0.0 { 1 }"
try GnssFiles $m "if system == b'S' { self.scale = Some(FileScale::Utc(self.utc)); }" "if system == b'S' { self.scale = Some(FileScale::Gps); }"
CASES="8 combinations"
m=src/gnss/header.rs
try GnssFiles $m "[_, b'1', b'E'] => b'C'," "[_, _, b'E'] => b'C',"
CASES=6
m=src/ephemeris/decimal.rs
try EphemerisFile $m "else if (-3..0).contains(&exponent) {" "else if (-2..0).contains(&exponent) {"
try EphemerisFile $m "if value.is_sign_negative() { out.push('-'); }
    if value.is_infinite()" "if value < 0.0 { out.push('-'); }
    if value.is_infinite()"
m=src/ephemeris/mod.rs
try EphemerisFile $m "(Self::Eme2000, Target::Gcrf) => still(gcrf_to_eme2000().revert())," "(Self::Eme2000, Target::Gcrf) => still(gcrf_to_eme2000()),"
try EphemerisFile $m "earth.gcrf_to_itrf(date, None).after(gcrf_to_eme2000().revert())" "earth.gcrf_to_itrf(date, None)"
try EphemerisFile $m "(Self::Teme, Target::Itrf) => teme_to_gcrf(date).then(&earth.gcrf_to_itrf(date, None))," "(Self::Teme, Target::Itrf) => earth.gcrf_to_itrf(date, None),"
try EphemerisFile $m "if self.samples as usize * (self.derivatives + 1) > MAX_CONDITIONS" "if self.samples as usize * (self.derivatives + 1) >= MAX_CONDITIONS"
try EphemerisFile $m "scaled(2, 0.5)" "scaled(2, 1.0)"
try EphemerisFile $m "if date < first || date > last" "if date < first || date >= last"
try EphemerisFile $m ".unwrap_or_else(|| points.partition_point(|p| at(p) <= date) - 1)" ".unwrap_or(guess)"
try EphemerisFile $m "(i.saturating_sub((samples - 1) / 2) + samples)" "(i.saturating_sub(samples / 2) + samples)"
try EphemerisFile $m "partition_point(|s| s.0 <= date)" "partition_point(|s| s.0 < date)"
try EphemerisFile $m "sorted.sort_by_key(|p| p.date.chronological());" "sorted.sort_by_key(|p| std::cmp::Reverse(p.date));"
m=src/ephemeris/oem.rs
try EphemerisFile $m "[from.unwrap_or(start), to.unwrap_or(stop)]" "[start, to.unwrap_or(stop)]"
try EphemerisFile $m "[from.unwrap_or(start), to.unwrap_or(stop)]" "[from.unwrap_or(start), stop]"
try EphemerisFile $m "m.degree as i64 + 1, derivatives" "m.degree as i64, derivatives"
try EphemerisFile $m "1.0e6 * plain_number(word).map_err(|_| t.wrong_line(&text))?" "plain_number(word).map_err(|_| t.wrong_line(&text))? * 1000.0 * 1000.0"
try EphemerisFile $m "_ if center != \"EARTH\" =>" "_ if center.is_empty() =>"
try EphemerisFile $m "\"GCRF\" | \"ICRF\" => Frame::Gcrf," "\"GCRF\" => Frame::Gcrf,"
try EphemerisFile $m "\"EME2000\" | \"J2000\" => Frame::Eme2000," "\"EME2000\" => Frame::Eme2000,"
try EphemerisFile $m "\"REF_FRAME_EPOCH\" => m.frame_epoch = Some(uppercase(t.content))," "\"REF_FRAME_EPOCH\" => {}"
try EphemerisFile $m "if t.kind == Kind::Entry { block.comments.push(normalized(t.content)); }" "{}"
m=src/ephemeris/oem_writer.rs
try EphemerisFile $m "out.date(\"USEABLE_STOP_TIME\", m.useable[1]);
    out.date(\"STOP_TIME\", Some(m.span[1]));" "out.date(\"STOP_TIME\", Some(m.span[1]));
    out.date(\"USEABLE_STOP_TIME\", m.useable[1]);"
try EphemerisFile $m "push_value(&mut out.text, v / 1.0e3);" "push_value(&mut out.text, v * 1.0e-3);"
try EphemerisFile $m "push_value(&mut out.text, v / 1.0e6);" "push_value(&mut out.text, v * 1.0e-6);"
m=src/ephemeris/stk.rs
try EphemerisFile $m "frame: Frame::Itrf, unit" "frame: Frame::Gcrf, unit"
try EphemerisFile $m "\"icrf\" | \"inertial\" => Frame::Gcrf" "\"icrf\" => Frame::Gcrf, \"inertial\" => Frame::Eme2000"
try EphemerisFile $m "starts && last.date != point.date" "starts"
try EphemerisFile $m "let starts = boundary && self.points.is_empty();" "let starts = false;"
try EphemerisFile $m "full.split('#').next()" 'full.split(" #").next()'
try EphemerisFile $m "self.samples = count()? as i64 + 1" "self.samples = count()? as i64"
try EphemerisFile $m "digits(year, 4)?, month" "digits(year, 4)?, month.min(11)"
m=src/ephemeris/cpf.rs
try EphemerisFile $m "(\"H2\", \"H3 H4 H5 H9 00\")" "(\"H2\", \"H3 H4 H9 00\")"
try EphemerisFile $m "(\"H4\", \"H5 H9 00\")" "(\"H4\", \"H9 00\")"
try EphemerisFile $m "if self.version == 2 { self.sub_daily_sequence" "if self.version >= 1 { self.sub_daily_sequence"
CASES="8 antennas"
m=src/gnss/antenna.rs
try GnssFiles $m "I01 I05 I09 S01" "I01 I05 S01"
try GnssFiles $m "\"QZSS-2I\",
    \"QZSS-2G\"]" "\"QZSS-2I\",
    \"QZSS-2X\"]"
try GnssFiles $m "(x.floor() as i32).min(n as i32 - 2).max(0)" "(x.floor() as i32).min(n as i32 - 1).max(0)"
try GnssFiles $m "(x.floor() as i32).min(n as i32 - 2).max(0)" "(x.round() as i32).min(n as i32 - 2).max(0)"
try GnssFiles $m "let above = below + v.step;" "let above = v.start + (j + 1) as f64 * v.step;"
try GnssFiles $m "(polar - below) * row.get(j + 1)? + (above - polar) * row[j]) / v.step" "(polar - below) / v.step * row.get(j + 1)? + (above - polar) / v.step * row[j])"
try GnssFiles $m "normalize_angle(azimuth, PI)" "normalize_angle(azimuth, 0.0)"
try GnssFiles $m 'let after = before + azimuth_step;' 'let after = (i + 1) as f64 * azimuth_step;'
try GnssFiles $m "(x + 0.5).floor() as i64" "x as i64"
try GnssFiles $m "if azimuth <= 90.0 { 90.0 } else { 450.0 }" "if azimuth < 90.0 { 90.0 } else { 450.0 }"
try GnssFiles $m 'table.values.copy_within(..table.columns, last * table.columns);' ''
try GnssFiles $m "in draft.single.iter_mut().zip(words().skip(1)) { *v = as_java(word)? * MM; }" "in draft.single.iter_mut().zip(words().skip(1)) { *v = as_java(word)? / 1000.0; }"
try GnssFiles $m 'real(row, 0, 10)? * MM, ' 'real(row, 0, 10)? / 1000.0, '
try GnssFiles $m '[real(row, 0, 10)? * MM, real(row, 10, 10)? * MM,' '[real(row, 10, 10)? * MM, real(row, 0, 10)? * MM,'
try GnssFiles $m 'FileScale::Gps.calendar(' 'FileScale::Tai.calendar('
CASES="8 observations"
m=src/gnss/hatanaka.rs
try GnssFiles $m "if self.known < self.order { self.known += 1; }" "if self.known + 1 < self.order { self.known += 1; }"
try GnssFiles $m "width.saturating_sub(digits.len() + 1 + negative as usize)" "width.saturating_sub(digits.len() + 1)"
try GnssFiles $m "if negative { out.push(b'-'); }" "if negative && self.state[0] < -999 { out.push(b'-'); }"
try GnssFiles $m "start > digits.len() - decimals" "start >= digits.len() - decimals"
try GnssFiles $m "b'&' => *s = b' ', _" "b'&' => {} _"
try GnssFiles $m "start? == reset" "start? == b'>'"
try GnssFiles $m "(41, b'>', 15, 12)" "(41, b'>', 14, 12)"
try GnssFiles $m "unwrap_or_default().chunks(36)" "unwrap_or_default().chunks(39)"
try GnssFiles $m "resize(self.out.len() + 32, b' ')" "resize(self.out.len() + 31, b' ')"
try GnssFiles $m 'if old && i > 0 && i % 5 == 0' 'if old && i > 0 && i % 6 == 0'
try GnssFiles $m ".or_else(|| (0..self.satellites.len()).find(known))" ""
m=src/gnss/observation.rs
try GnssFiles $m "if version > 3.0 { 4 } else { 1 }" "if version >= 3.0 { 4 } else { 1 }"
try GnssFiles $m "map_or(1.0, |s| 1.0 / s.factor)" "map_or(1.0, |s| s.factor)"
try GnssFiles $m "if name.len() < 3 { format!(\"L{name}\") }" "if name.len() < 3 { format!(\"C{name}\") }"
try GnssFiles $m "(19..57).step_by(4)" "(19..55).step_by(4)"
try GnssFiles $m "(4..60).step_by(7)" "(4..53).step_by(7)"
try GnssFiles $m "(6..=54).step_by(6)" "(6..=48).step_by(6)"
try GnssFiles $m "h.version >= 2.2 ||" "h.version >= 2.1 ||"
try GnssFiles $m "field(line, 68, 12)?" "field(line, 68, 11)?"
try GnssFiles $m "field(line, 41, 15)?" "field(line, 41, 14)?"
try GnssFiles $m "self.skipping = flag == 6;" "self.skipping = false;"
try GnssFiles $m "raw.since(*d).abs() < 1.0e-6" "raw.since(*d).abs() < 1.0e-9"
try GnssFiles $m "if h.clock_applied { return; }" ""
try GnssFiles $m "raw.shifted(-self.epoch.clock);" "raw.shifted(self.epoch.clock);"
try GnssFiles $m "(32..68).step_by(3)" "(32..65).step_by(3)"
try GnssFiles $m "total.min(self.filled + 5)" "total.min(self.filled + 4)"
try GnssFiles $m "wanted = rint(factor).max(0.0);
            if (factor - wanted).abs() > 0.01" "wanted = rint(factor).max(0.0);
            if (factor - wanted).abs() > 0.001"
try GnssFiles $m "if self.done == 1 { self.open_epoch(how)?; }" "if self.done == self.expected { self.open_epoch(how)?; }"
CASES="8 stations,biases"
m=src/gnss/sinex.rs
try GnssFiles $m "const YEAR: f64 = 31557600.0;" "const YEAR: f64 = 31556952.0;"
try GnssFiles $m 'Some(b'"'"'m'"'"')) => (1.0e-3,' 'Some(b'"'"'m'"'"')) => (1.0000000000000002e-3,'
try GnssFiles $m "prefix * (1.0 / 60.0 * (1.0 / 60.0 * to_radians(1.0)))" "prefix * (1.0 / 60.0 * (1.0 / 60.0)) * to_radians(1.0)"
try GnssFiles $m "DAY * (day.wrapping_sub(1)) as f64" "DAY * day as f64"
try GnssFiles $m "value / YEAR" "value * (1.0 / YEAR)"
try GnssFiles $m "if is_amplitude { value } else { value * YEAR }" "value * YEAR"
try GnssFiles $m "let [z, x, y] = vector(row, start, 6)?;" "let [x, y, z] = vector(row, start, 6)?;"
try GnssFiles $m '["E01", "E05", "E06", "E07", "E08"]' '["E01", "E05", "E07", "E06", "E08"]'
try GnssFiles $m "match &motion[4..] { \"E\" => Axis::East, \"N\" => Axis::North" "match &motion[4..] { \"N\" => Axis::East, \"E\" => Axis::North"
try GnssFiles $m "|| from < self.start" "|| from <= self.start.map(|s| s.shifted(-1.0e9))"
try GnssFiles $m "let later = match (self.end, until)" "let later = true || match (self.end, until)"
try GnssFiles $m "b.span.from <= date && date < b.span.until" "b.span.from <= date && date <= b.span.until"
CASES=6
m=src/ephemeris/decimal.rs
try EphemerisFile $m "(fraction, -1076)" "(fraction, -1075)"
try EphemerisFile $m "let wide = m != 1 << 52 || raw <= 1;" "let wide = true;"
try EphemerisFile $m "else if divisible_by_power_of_5(of[1], q) { found[1] -= 1; }" ""
try EphemerisFile $m "else if even { low_exact = divisible_by_power_of_5(of[2], q); }" ""
try EphemerisFile $m "else if q < 63 { exact" "else if q < 20 { exact"
try EphemerisFile $m "if (-3..7).contains(&exponent) { 0 } else { 100 }" "0"
try EphemerisFile $m "last > 5 || last == 5 && !(exact && v.is_multiple_of(2))" "last >= 5"
try EphemerisFile $m "(v == low && !(low_exact && even) || up)" "(v == low || up)"
try EphemerisFile $m "if low_exact && even {" "if false {"
try EphemerisFile $m "if (0..7).contains(&exponent) {" "if (0..8).contains(&exponent) {"
try EphemerisFile $m "if value.is_infinite() { return out.push_str(\"Infinity\"); }" "if value.is_infinite() { return out.push_str(\"Inf\"); }"
m=src/ephemeris/mod.rs
try EphemerisFile $m "Ok(i) => hidden.push(std::mem::replace(&mut spans[i].1, number))," "Ok(_) => {}"
try EphemerisFile $m "text.strip_suffix(['d', 'D', 'f', 'F'])" "text.strip_suffix(['d', 'D', 'f'])"
try EphemerisFile $m "|| c == '.') =>" ") =>"
m=src/ephemeris/oem.rs
try EphemerisFile $m "let id = if object_id == \"UNKNOWN\" { &object_name } else { &object_id };" "let id = &object_id;"
try EphemerisFile $m "block.without_acceleration |= n == 7;" "block.without_acceleration = n == 7;"
try EphemerisFile $m "block.without_acceleration |= without_acceleration;" "block.without_acceleration = without_acceleration;"
try EphemerisFile $m "[\"HERMITE\", \"LAGRANGE\", \"LINEAR\", \"PROPAGATE\"]" "[\"HERMITE\", \"LAGRANGE\", \"PROPAGATE\", \"PROPAGATE\"]"
try EphemerisFile $m "if k > 5 && without_acceleration { 0.0 } else { f64::NAN }" "0.0"
m=src/ephemeris/oem_writer.rs
try EphemerisFile $m "if m.degree >= 0 {" "if m.degree > 0 {"
try EphemerisFile $m "number(out, name, v / 1.0e3, unit)" "number(out, name, v * 1.0e-3, unit)"
try EphemerisFile $m "c.matrix[i][j] / 1.0e6, unit" "c.matrix[i][j] / 1.0e3 / 1.0e3, unit"
try EphemerisFile $m "[\"km**2\", \"km**2/s\", \"km**2/s**2\"]" "[\"km**2\", \"km**2/s\", \"km**2/s\"]"
try EphemerisFile $m "\"km/s**2\")];" "\"km/s2\")];"
m=src/ephemeris/stk.rs
try EphemerisFile $m "samples: 6, frame" "samples: 5, frame"
try EphemerisFile $m '"kilometers") if !glued => self.unit = 1000.0' '"kilometers") if !glued => self.unit = 1.0'
try EphemerisFile $m "\"aug\", \"sep\", \"oct\"" "\"aug\", \"oct\", \"sep\""
m=src/ephemeris/cpf.rs
try EphemerisFile $m "let leap = fields.whole(4)?;" "let leap = 0;"
try EphemerisFile $m "let velocity = fields.vector(2, 1.0)?;" "let velocity = fields.vector(2, 1000.0)?;"
try EphemerisFile $m "line[2..].split(\"00\").next()?" "line[2..]"
try EphemerisFile $m "[1.0, 1.0e-6, 1.0e-6, 1.0, 1.0]" "[1.0, 1.0e-6, 1.0, 1.0, 1.0]"
try EphemerisFile $m "[1.0, 1.0e-6, 1.0e-6, 1.0, 1.0].into_iter().enumerate().take(if self.version == 2 { 5 } else { 4 })" "[1.0, 1.0e-6, 1.0e-6, 1.0, 1.0].into_iter().enumerate().take(4)"
try EphemerisFile $m "self.center_of_mass_corrected = n[5] == 1;" "self.center_of_mass_corrected = n[5] >= 1;"
try EphemerisFile $m "1 => Frame::Tod," ""
try EphemerisFile $m "(0..86401).contains(&time.seconds)" "(0..86400).contains(&time.seconds)"
try EphemerisFile $m "let more = time - TimeOffset::new(86399, 0);" "let more = time - TimeOffset::new(86400, 0);"
try EphemerisFile $m "self.step = n[0];" "self.step = n[0].abs();"
m=src/ephemeris/decimal.rs
try EphemerisFile $m "if q <= 21 {" "if q <= 1 {"
m=src/ephemeris/oem.rs
try EphemerisFile $m "if n != 7 && n != 10" "if n < 7"
try EphemerisFile $m "Unit::km(2, (i / 3 + j / 3) as i8)" "Unit::km(2, (i / 3) as i8)"
try EphemerisFile $m "Unit::km(1, k as i8 / 3)" "Unit::km(1, (k as i8 / 3).min(1))"
try EphemerisFile $m "if self.matrix.is_none() { self.row = 0; } else if self.row > 0" "if self.matrix.is_none() { self.row = 0; } else if self.row > 9"
CASES="40 clocks,observations,combinations"
m=src/gnss/clock.rs
try GnssFiles $m "\"IGS\" | \"IGB\" | \"IGC\" | \"SLR\"" "\"IGS\" | \"IGB\" | \"SLR\""
CASES="8 observations,clocks,combinations"
m=src/gnss/header.rs
try GnssFiles $m "\"C1N\" | \"C2N\" =>" "\"C1N\" =>"
try GnssFiles $m "if year >= 80 { 1900 + year }" "if year > 80 { 1900 + year }"
try GnssFiles $m "if year < 100 { four_digits(year) }" "if year <= 100 { four_digits(year) }"
CASES="8 antennas"
m=src/gnss/antenna.rs
try GnssFiles $m "date <= s.until)" "date < s.until)"
try GnssFiles $m "if satellite.system == b'M' { return self.unable(row); }" ""
CASES="8 observations"
m=src/gnss/hatanaka.rs
try GnssFiles $m 'if number(&self.epoch, flag_column, 1)? < 2 {' 'if number(&self.epoch, flag_column, 1)? < 3 {'
try GnssFiles $m "(32, b'&', 12, 9)" "(32, b'&', 12, 8)"
m=src/gnss/observation.rs
try GnssFiles $m ".filter(|&n| n != -1)," ","
try GnssFiles $m "row.integer(0, 6)?.max(1), row.integer(6, 6)?" "row.integer(0, 6)?.abs(), row.integer(6, 6)?"
try GnssFiles $m "integer(line, 57, 5)? as f64 * 1.0e-12" "integer(line, 57, 5)? as f64 * 1.0e-11"
try GnssFiles $m "raw.since(*d).abs() < 1.0e-6" "raw.since(*d).abs() < 1.0e-1"
try GnssFiles $m 'if now < first.min(last) || now > first.max(last)' 'if now < first || now > last'
CASES="8 stations,biases"
m=src/gnss/sinex.rs
try GnssFiles $m 'Some(b'"'"'p'"'"')) => (1.0e-12,' 'Some(b'"'"'p'"'"')) => (1.0e-10,'
try GnssFiles $m "(b'R', 5) => \"R03\"" "(b'R', 3) => \"R03\""
try GnssFiles $m "key(&antenna.radome, \"-----\")).or_else(|| key(\"NONE\", &antenna.serial))" "key(\"NONE\", &antenna.serial)).or_else(|| key(&antenna.radome, \"-----\"))"
try GnssFiles $m "if signals[0].starts_with('C') { SPEED_OF_LIGHT }" "if kind == \"DSB\" || signals[0].starts_with('C') { SPEED_OF_LIGHT }"
try GnssFiles $m "\"S\" => Some(FileScale::Utc(self.utc))," ""
CASES=600
m=src/gnss/rinex.rs
try RinexWriter $m "_ => { d.issue = last as i32;" "_ => { d.issue = rint(last) as i32;"
try RinexWriter $m "if message == Lnav { d.codes = [f.integer(2)?, f.integer(4)?]; }" "if message == Lnav { d.codes = [f.integer(4)?, f.integer(2)?]; }"
try RinexWriter $m "if message == L1nv { d.flags = f.integer(4)?; }" "if message == L1nv { d.flags = f.integer(3)?; }"
try RinexWriter $m "filter(|t| (0..4).contains(t))" "filter(|t| (1..4).contains(t))"
try RinexWriter $m "else { [d.accuracy[1], d.accuracy[2]] = [f.integer(3)?, f.integer(4)?]; }" "else { [d.accuracy[2], d.accuracy[1]] = [f.integer(3)?, f.integer(4)?]; }"
try RinexWriter $m "if message == L1nv { d.corrections[4] = fourth; }" "if message == L1nv { d.corrections[5] = fourth; }"
try RinexWriter $m "8 if message == Cnv2 => d.corrections[4..].copy_from_slice(&[f.real(1)?, f.real(2)?])," "8 if message == Cnv2 => d.corrections[4..].copy_from_slice(&[f.real(2)?, f.real(1)?]),"
try RinexWriter $m "let values = [real(2, 12)?, real(14, 12)?, real(26, 12)?, real(38, 12)?];" "let values = [real(2, 12)?, real(14, 12)?, real(26, 12)?, real(38, 11)?];"
try RinexWriter $m "b'I' => Calendar::Navic, b'E' => Calendar::Galileo, b'C' => Calendar::Beidou,
                    system => return self.how.fail(Error::new(Orekit::InvalidSatelliteSystem, [system_name(system)]))" "b'I' => Calendar::Navic, b'E' => Calendar::Galileo, b'C' => Calendar::Gps,
                    system => return self.how.fail(Error::new(Orekit::InvalidSatelliteSystem, [system_name(system)]))"
try RinexWriter $m "b'I' => Calendar::Navic, b'E' => Calendar::Galileo, b'C' => Calendar::Beidou,
                    system => return self.how.fail(Error::new(Orekit::InvalidSatelliteSystem, [system_name(system)]))" "b'I' => Calendar::Navic, b'E' => Calendar::Gps, b'C' => Calendar::Beidou,
                    system => return self.how.fail(Error::new(Orekit::InvalidSatelliteSystem, [system_name(system)]))"
try RinexWriter $m "FileScale::Glonass(self.utc).epoch(&day)" "FileScale::Utc(self.utc).epoch(&day)"
try RinexWriter $m "if h.system == b'C' { Calendar::Beidou } else { Calendar::Gps }" "Calendar::Gps"
try RinexWriter $m "if h.system == b'R' { None }" "if h.system == b'S' { None }"
try RinexWriter $m "if self.version <= 4.01 { usize" "if self.version < 4.01 { usize"
CASES=maps
m=src/ionosphere/ionex.rs
try Ionosphere $m "const TURN: f64 = 7.292115e-5;" "const TURN: f64 = 7.2921151467e-5;"
try Ionosphere $m 'spans.partition_point(|s| s.0 <= date)' 'spans.partition_point(|s| s.0 < date)'
try Ionosphere $m 'Some((self.files.len(), i)))' 'Some((self.files.len(), i.max(1) - 1)))'
try Ionosphere $m '&& *end == date' '&& *end < date'
try Ionosphere $m "slant(elevation, file.radius, file.height)" "slant(elevation, earth.radius, file.height)"
try Ionosphere $m "Vector3::combine([1.0, 1.0e6], [from, sight]) - from" "sight"
try Ionosphere $m "let radius = altitude + earth.radius;" "let radius = altitude + 6371000.0;"
try Ionosphere $m "copysign((from - closest).dot(direction))" "copysign(1.0)"
try Ionosphere $m "if missing.abs() <= 1.0e-6" "if missing.abs() <= 1.0e-5"
try Ionosphere $m "k += missing / g.zenith().dot(direction);" "k += missing;"
try Ionosphere $m "if dt[0].abs() <= dt[1].abs() { 0 }" "if dt[0].abs() < dt[1].abs() { 0 }"
try Ionosphere $m "(dt[0] * c[1] - dt[1] * c[0]) / (dt[0] - dt[1])" "(dt[0] / (dt[0] - dt[1]) * c[1] - dt[1] / (dt[0] - dt[1]) * c[0])"
try Ionosphere $m "normalize_angle(dt[i] * TURN + longitude, 0.0)" "dt[i] * TURN + longitude"
try Ionosphere $m "((x1 - x0) * (y1 - y0))" "(x1 - x0) / (y1 - y0)"
try Ionosphere $m "(dy0 * z11 + dy1 * z10)" "(dy1 * z10 + dy0 * z11 * 1.0000000000000002)"
try Ionosphere $m "partition_point(|&k| k <= v)" "partition_point(|&k| k < v)"
try Ionosphere $m "clamp(1, grid.len() - 1) - 1" "clamp(1, grid.len()) - 1"
try Ionosphere $m 'real(line, 3, 5))? * 1000.0' 'real(line, 3, 5))? * 999.0'
try Ionosphere $m "!= \"NONE\"" "!= \"COSZ\""
try Ionosphere $m "integer(line, 4, 2)?" "integer(line, 5, 1)?"
try Ionosphere $m "while v <= a.max(b)" "while v < a.max(b)"
try Ionosphere $m "lines.push(to_radians(v)); v += step;" "lines.push(to_radians(a.min(b) + lines.len() as f64 * step * 1.0000000000000002)); v += step;"
try Ionosphere $m 'values[..size].rchunks(longitudes.len())' 'values[..size].chunks(longitudes.len())'
try Ionosphere $m "v as f64 * factor" "v as f64 / pow(10.0, -self.exponent as f64)"
CASES=2
m=src/ccsds/token.rs
try Ccsds $m "if !self.closed { self.lines.push(normalized(t.content)); }" "if !self.closed { self.lines.push(t.content.to_string()); }"
try Ccsds $m "for _ in 0..100 {" "for _ in 0..4 {"
try Ccsds $m "if value.is_some() && self.version < since" "if value.is_some() && self.version <= since"
try Ccsds $m "c.is_ascii_uppercase() || c.is_ascii_digit() || *c == b'_')" "c.is_ascii_uppercase() || *c == b'_')"
try Ccsds $m "(content.len() < before.len() && !content.is_empty()" "(!content.is_empty()"
try Ccsds $m "if text.is_empty() || text == \"n/a\" { return Ok(None); }" "if text.is_empty() { return Ok(None); }"
try Ccsds $m "if !unit.same_dimension(&standard)" "if false && !unit.same_dimension(&standard)"
try Ccsds $m "if line.bytes().all(|c| c <= b' ') { continue; }" "if line.is_empty() { continue; }"
m=src/ccsds/block.rs
try Ccsds src/ccsds/times.rs "&& !text.contains('T')" "&& text.len() < 10"
try Ccsds $m "(self.next..keys.len()).chain(0..self.next)" "(self.next..keys.len())"
try Ccsds $m "if !notes.closed { notes.lines.append(&mut block.notes.lines); }" ""
try Ccsds $m "let [q1, q2, q3, q0] = numbers[..]" "let [q0, q1, q2, q3] = numbers[..]"
try Ccsds $m ".replace('1', \"X\").replace('2', \"Y\")" ".replace('1', \"Y\").replace('2', \"X\")"
try Ccsds $m "known = METHODS.into_iter().find(|m| *m == name.replace('-', \"_\"))" "known = METHODS.into_iter().find(|m| *m == name)"
m=src/ccsds/dump.rs
try Ccsds $m "pub fn number(&mut self, key: &str, value: f64) { if !value.is_nan()" "pub fn number(&mut self, key: &str, value: f64) { if value != 0.0 && !value.is_nan()"
m=src/ccsds/acm.rs
try Ccsds $m "(\"Q_DOT\", &[\"1/s\"; 4])" "(\"Q_DOT\", &[\"°/s\"; 4])"
try Ccsds $m "(\"QUATERNION_ANGVEL\", &[\"1\", \"1\", \"1\", \"1\", \"°²/s²\", \"°²/s²\", \"°²/s²\"])" "(\"QUATERNION_ANGVEL\", &[\"1\", \"1\", \"1\", \"1\", \"1\", \"°²/s²\", \"°²/s²\"])"
try Ccsds $m "number(\"NEXT_LEAP_TAIMUTC\", \"s\")," "number(\"NEXT_LEAP_TAIMUTC\", \"min\"),"
try Ccsds $m "number(\"TARGET_SPINRATE\", \"°/s\")" "number(\"TARGET_SPINRATE\", \"rad/s\")"
try Ccsds $m "number(\"SIGMA_V\", \"°/√s\")" "number(\"SIGMA_V\", \"°/s\")"
try Ccsds $m "number(\"RATE_PROCESS_NOISE_STDDEV\", \"°/√(s³)\")" "number(\"RATE_PROCESS_NOISE_STDDEV\", \"°/√s\")"
try Ccsds $m "if p.frame(\"CP_REF_FRAME\").is_some() { p.require(&[\"CP\"])?; }" ""
try Ccsds $m "Ok(motion.map(|m| if known { m } else { m.revert() }))" "Ok(motion)"
try Ccsds $m "\"NEXT_LEAP_TAIMUTC\" if m.get(\"NEXT_LEAP_EPOCH\").is_none() => {}" ""
try Ccsds $m "[e[0], e[3], e[6]], [e[1], e[4], e[7]], [e[2], e[5], e[8]]], 1.0e-10" "[e[0], e[3], e[6]], [e[1], e[4], e[7]], [e[2], e[5], e[8]]], 1.0e-9"
try Ccsds $m "if m.get(\"MAN_END_TIME\").is_some() && m.get(\"MAN_DURATION\").is_some()" "if false"
m=src/ccsds/aem.rs
try Ccsds $m "(true, true) => start >= old" "(true, true) => start > old"
try Ccsds $m "self.metadata.date(\"USEABLE_START_TIME\").or(self.metadata.date(\"START_TIME\"))" "self.metadata.date(\"START_TIME\")"
try Ccsds $m "if n as usize * 2 > MOST_CONDITIONS" "if n as usize * 2 >= MOST_CONDITIONS"
try Ccsds $m ".unwrap_or(1) as i64 + 1" ".unwrap_or(1) as i64 + 2"
try Ccsds $m "if layout.to_body || layout.kind.width() == 4 { layout.kind.width() } else { 10 }" "layout.kind.width()"
try Ccsds $m "if version >= 2.0 && m.flag(\"QUATERNION_TYPE\") == Some(true)" "if version > 2.0 && m.flag(\"QUATERNION_TYPE\") == Some(true)"
try Ccsds $m "if self.layout.scalar_first && kind != Sort::QuaternionRate" "if self.layout.scalar_first"
try Ccsds $m "if layout.scalar_first { i } else { i / 4 * 4 + (i + 3) % 4 }" "{ i / 4 * 4 + (i + 3) % 4 }"
try Ccsds $m "(\"NUTATION_PER\", \"s\")" "(\"NUTATION_PER\", \"\")"
try Ccsds $m "texts.next() } else { texts.next_back() }" "texts.next() } else { texts.next() }"
try Ccsds $m "body_rate = m.flag(\"RATE_FRAME\").unwrap_or(false) != " "body_rate = m.flag(\"RATE_FRAME\").unwrap_or(true) != "
m=src/ccsds/apm.rs
try Ccsds $m "number(\"QC_DOT\", \"1/s\")" "number(\"QC_DOT\", \"°/s\")"
try Ccsds $m "number(\"Z_RATE\", \"°/s\")," "number(\"Z_RATE\", \"1/s\"),"
try Ccsds $m "number(\"NUTATION_VEL\", \"°/s\")," "number(\"NUTATION_VEL\", \"1/s\"),"
try Ccsds $m "same(\"I13\", \"IXZ\"), same(\"I23\", \"IYZ\")" "same(\"I13\", \"IYZ\"), same(\"I23\", \"IXZ\")"
try Ccsds $m "number(\"MAN_DELTA_MASS\", \"kg\")" "number(\"MAN_DELTA_MASS\", \"g\")"
try Ccsds $m "block.flag(\"RATE_FRAME\").unwrap_or(false) == block.frame" "block.flag(\"RATE_FRAME\").unwrap_or(false) != block.frame"
try Ccsds $m "let owner = self.quaternion.as_ref().unwrap_or(block);" "let owner = block;"
try Ccsds $m "if angles.iter().any(|a| a.is_nan()) => (e, Sort::QuaternionEulerRates" "if angles.iter().all(|a| a.is_nan()) && false => (e, Sort::QuaternionEulerRates"
try Ccsds $m "for names in [&MOMENTUM, &NUTATION] { if names.iter().all(|n| s.get" "for names in [&NUTATION, &MOMENTUM] { if names.iter().all(|n| s.get"
m=src/ccsds/cdm.rs
try Ccsds $m "number(\"RELATIVE_VELOCITY_N\", \"m/s\"), number(\"APPROACH_ANGLE\", \"°\")" "number(\"RELATIVE_VELOCITY_N\", \"km/s\"), number(\"APPROACH_ANGLE\", \"°\")"
try Ccsds $m "number(\"APPROACH_ANGLE\", \"°\")" "number(\"APPROACH_ANGLE\", \"1\")"
try Ccsds $m "number(\"RESIDUALS_ACCEPTED\", \"%\")" "number(\"RESIDUALS_ACCEPTED\", \"1\")"
try Ccsds $m "number(\"ACTUAL_OD_SPAN\", \"d\")" "number(\"ACTUAL_OD_SPAN\", \"s\")"
try Ccsds $m "number(\"AREA_ALONG_OEB_MIN\", \"m²\")" "number(\"AREA_ALONG_OEB_MIN\", \"m\")"
try Ccsds $m "number(\"PERIAPSIS_ALTITUDE\", \"km\")" "number(\"PERIAPSIS_ALTITUDE\", \"m\")"
try Ccsds $m "number(\"INCLINATION\", \"°\")" "number(\"INCLINATION\", \"1\")"
try Ccsds $m "number(\"SEDR\", \"W/kg\")" "number(\"SEDR\", \"1\")"
try Ccsds $m "number(\"CTHR_THR\", \"m²/s⁴\"),
]);

static XYZ" "number(\"CTHR_THR\", \"m²/s³\"),
]);

static XYZ"
try Ccsds $m "number(\"CTDOT_RDOT\", \"m²/s²\"), number(\"CTDOT_TDOT\"" "number(\"CTDOT_TDOT_\", \"m²/s²\"), number(\"CTDOT_TDOT\""
try Ccsds $m "number(\"CDRG_XDOT\", \"m³/(kg.s)\")" "number(\"CDRG_XDOT\", \"m³/kg\")"
try Ccsds $m "vectors.truncate(3)" "vectors.truncate(4)"
try Ccsds $m "if r.present(&vectors[..3]).is_err() { vectors.drain(..3); }" ""
try Ccsds $m "RTN.keys[..21].iter()" "RTN.keys[..20].iter()"
try Ccsds $m "c.table.keys[..21].iter().try_for_each(|k| c.require(" "c.table.keys[..20].iter().try_for_each(|k| c.require("
try Ccsds $m "if taken {
            comments.add(t);
            comments.closed = true;" "if taken {
            comments.add(t);"
try Ccsds $m "if created || n != OTHER_COVARIANCE {" "if created {"
try Ccsds $m "for o in &mut self.objects { o.user = user.clone(); }" ""
try Ccsds $m "f.name == \"GCRF\" || f.name == \"EME2000\"" "f.name == \"GCRF\""
try Ccsds $m "metadata.set(\"ORBIT_CENTER\", Value::Center(Center::new(\"EARTH\")));" ""
try Ccsds $m "if t.kind == Kind::Entry && t.name == \"OBJECT\" { metadata.set(\"TIME_SYSTEM\", Value::Choice(\"UTC\")); }" ""
m=src/ccsds/ocm.rs
try Ccsds $m "(\"ADBARV\", &[\"°\", \"°\", \"°\", \"°\", \"km\", \"km/s\"])" "(\"ADBARV\", &[\"°\", \"°\", \"°\", \"°\", \"km\", \"m/s\"])"
try Ccsds $m "&[\"km²/s\", \"km²/s\", \"km²/s\", \"°\", \"°\", \"°\"]" "&[\"km²/s\", \"km²/s\", \"km/s\", \"°\", \"°\", \"°\"]"
try Ccsds $m "(\"DELAUNAYMOD\", &[\"√km\", \"√km\", \"√km\", \"°\", \"°\", \"°\"])" "(\"DELAUNAYMOD\", &[\"√km\", \"√km\", \"km\", \"°\", \"°\", \"°\"])"
try Ccsds $m "(\"ONSTATION\", &[\"km\", \"1\", \"1\", \"1\", \"1\", \"°\"])" "(\"ONSTATION\", &[\"km\", \"1\", \"1\", \"1\", \"°\", \"°\"])"
try Ccsds $m "(\"ACC_DIR_SIGMA\", \"°\")" "(\"ACC_DIR_SIGMA\", \"%\")"
try Ccsds $m "(\"DEPLOY_DV_CDA\", \"m²\")" "(\"DEPLOY_DV_CDA\", \"m\")"
try Ccsds $m "(\"DEPLOY_DV_SIGMA\", \"%\")" "(\"DEPLOY_DV_SIGMA\", \"n/a\")"
try Ccsds $m "(\"DELTA_MASS\", \"kg\")" "(\"DELTA_MASS\", \"g\")"
try Ccsds $m "number(\"TIME_SPAN\", \"d\")" "number(\"TIME_SPAN\", \"s\")"
try Ccsds $m "number(\"SOLAR_RAD_UNCERTAINTY\", \"%\")" "number(\"SOLAR_RAD_UNCERTAINTY\", \"1\")"
try Ccsds $m "number(\"AVG_MANEUVER_FREQ\", \"#/yr\")" "number(\"AVG_MANEUVER_FREQ\", \"1\")"
try Ccsds $m "number(\"DV_REMAINING\", \"km/s\")" "number(\"DV_REMAINING\", \"m/s\")"
try Ccsds $m "number(\"ATT_POINTING\", \"°\")" "number(\"ATT_POINTING\", \"1\")"
try Ccsds $m "number(\"COV_CONFIDENCE\", \"%\").open()" "number(\"COV_CONFIDENCE\", \"1\").open()"
try Ccsds $m "number(\"DC_PA_STOP_ANGLE\", \"°\").open()" "number(\"DC_PA_STOP_ANGLE\", \"1\").open()"
try Ccsds $m "number(\"CENTRAL_BODY_ROTATION\", \"°/s\")" "number(\"CENTRAL_BODY_ROTATION\", \"1/s\")"
try Ccsds $m "number(\"FIXED_Y10P7_MEAN\", \"SFU\")" "number(\"FIXED_Y10P7_MEAN\", \"1\")"
try Ccsds $m "number(\"FIXED_GEOMAG_DST\", \"nT\")" "number(\"FIXED_GEOMAG_DST\", \"T\")"
try Ccsds $m "number(\"OD_CONFIDENCE\", \"%\")" "number(\"OD_CONFIDENCE\", \"1\")"
try Ccsds $m "number(\"MAXIMUM_OBS_GAP\", \"d\")" "number(\"MAXIMUM_OBS_GAP\", \"s\")"
try Ccsds $m "Keplerian::new([a, ecc, i, perigee, node, anomaly], sort)" "Keplerian::new([a, ecc, i, node, perigee, anomaly], sort)"
try Ccsds $m "(size / (1.0 - (ex * ex + ey * ey)), Anomaly::True)" "(size / (1.0 - ex * ex - ey * ey), Anomaly::True)"
try Ccsds $m "if sense < 0.0 {" "if sense <= 1.0 {"
try Ccsds $m "p.scale(-mu / (r2 * r2.sqrt()))" "p.scale(-mu / r2 / r2.sqrt())"
try Ccsds $m "\"NEXT_LEAP_TAIMUTC\" if m.get(\"NEXT_LEAP_EPOCH\").is_none() => {}" ""
try Ccsds $m "near(\"SCLK_OFFSET_AT_EPOCH\", 0.0) && near" "near(\"SCLK_OFFSET_AT_EPOCH\", 0.0) || near"
try Ccsds $m "\"TRAJ_FRAME_EPOCH\" if m.date(k.name) == zero => {}" ""
try Ccsds $m "row[at(i, j)] / units[j].scale / units[i].scale" "row[at(i, j)] / units[i].scale / units[j].scale"
try Ccsds $m "factors: [units[column].scale, units[row].scale]" "factors: [units[row].scale, units[column].scale]"
try Ccsds $m "row[at] = plain_number(word)? * a * b" "row[at] = plain_number(word)? * (a * b)"
try Ccsds $m "\"UTMWCC\" if j < i => row[at(i, j)] / (row[at(i, i)] * row[at(j, j)]).sqrt()" "\"UTMWCC\" if j < i => row[at(i, j)] / (row[at(i, i)].sqrt() * row[at(j, j)].sqrt())"
try Ccsds $m "if is_time(1) { 2 } else { 1 }" "1"
try Ccsds $m "(None, None) => true" "(None, None) => false"
try Ccsds $m "(\"INTERPOLATION_DEGREE\", Value::Integer(3))" "(\"INTERPOLATION_DEGREE\", Value::Integer(2))"
try Ccsds $m 'check_metadata(self.metadata.as_ref().ok_or_else(|| Error::unchecked("no segment is open"))?)?;' ""
try Ccsds $m "if metadata.integer(\"ORB_REVNUM\").is_some() { metadata.require(&[\"ORB_REVNUM_BASIS\"])?; }" ""
m=src/ccsds/tdm.rs
try Ccsds $m "\"STEC\" => \"TECU\"" "\"STEC\" => \"1\""
try Ccsds $m "\"RHUMIDITY\" => \"%\"" "\"RHUMIDITY\" => \"1\""
try Ccsds $m "\"RCS\" => \"m²\", \"STEC\"" "\"RCS\" => \"km²\", \"STEC\""
try Ccsds $m "\"DOPPLER_INSTANTANEOUS\" | \"DOPPLER_INTEGRATED\" => \"km/s\"" "\"DOPPLER_INTEGRATED\" => \"km/s\""
try Ccsds $m "\"PRESSURE\" => \"hPa\"" "\"PRESSURE\" => \"Pa\""
try Ccsds $m "number(\"CORRECTION_ABERRATION_DIURNAL\", \"°\")" "number(\"CORRECTION_ABERRATION_DIURNAL\", \"1\")"
try Ccsds $m "number(\"CORRECTION_DOPPLER\", \"km/s\")" "number(\"CORRECTION_DOPPLER\", \"m/s\")"
try Ccsds $m "number(\"CORRECTION_ANGLE_2\", \"°\")" "number(\"CORRECTION_ANGLE_2\", \"1\")"
try Ccsds $m "\"XEYN\", \"XSYE\"" "\"XEYN\""
try Ccsds $m "\"s\" => SPEED_OF_LIGHT, \"RU\" => 1.0" "\"s\" => SPEED_OF_LIGHT, \"RU\" => 1000.0"
try Ccsds $m "\"RECEIVE_PHASE_CT_4\", \"RECEIVE_PHASE_CT_5\", \"TRANSMIT" "\"RECEIVE_PHASE_CT_5\", \"RECEIVE_PHASE_CT_4\", \"TRANSMIT"
try Ccsds $m "Some(_) => &[\"PATH_1\", \"PATH_2\"]" "Some(_) => &[\"PATH_2\", \"PATH_1\"]"
try Ccsds $m "\"INTERPOLATION_DEGREE\" if m.get(\"INTERPOLATION\").is_none() => {}" ""
m=src/ccsds/odm.rs
try Ccsds $m "number(\"AGOM\", \"m²/kg\")" "number(\"AGOM\", \"km²/kg\")"
try Ccsds $m "number(\"MEAN_MOTION_DDOT\", \"6rev/d³\")" "number(\"MEAN_MOTION_DDOT\", \"2rev/d³\")"
try Ccsds $m "number(\"CZ_DOT_Y\", \"km²/s\"), number(\"CZ_DOT_Z\", \"km²/s\")" "number(\"CZ_DOT_Y\", \"km²/s\"), number(\"CZ_DOT_Z\", \"km²/s²\")"
try Ccsds $m "fast::cbrt(mu / (n * n))" "fast::cbrt(mu / n / n)"
try Ccsds $m "block.set(\"CLASSIFICATION_TYPE\", Value::Text(\"U\".into()));" ""
try Ccsds $m "Some(4) => t.require(&[\"BTERM\", \"AGOM\"])" "Some(4) => t.require(&[\"BTERM\"])"
try Ccsds $m "c.require_all(2..23)?" "c.require_all(2..22)?"
try Ccsds $m ".unwrap_or(self.defaults.mass)" ".unwrap_or(1000.0)"
try Ccsds $m "Value::Number(crate::tle::MU)" "Value::Number(self.defaults.mu)"
try Ccsds $m "b.text(\"COV_REF_FRAME\").or(self.metadata.text(\"REF_FRAME\"))" "b.text(\"COV_REF_FRAME\")"
m=src/ccsds/write.rs
try Ccsds $m "if format.root != \"cdm\" { self.optional" "if true { self.optional"
try Ccsds $m "unwrap_or(\"OREKIT\")" "unwrap_or(\"orekit\")"
try Ccsds $m "offset.abs() <= self.style.offset" "offset.abs() < self.style.offset"
try Ccsds $m "offset.abs() <= self.style.offset" "offset <= self.style.offset"
try Ccsds $m "\"OD_EPOCH\" => false" "\"OD_EPOCH\" => true"
try Ccsds $m "_ => key.ends_with(\"EPOCH\")" "_ => false"
try Ccsds $m "self.width += 3;" "self.width += 2;"
try Ccsds $m "if second < 10.0 { \"0\" } else { \"\" }, if second" "if second <= 10.0 { \"0\" } else { \"\" }, if second"
try Ccsds $m "|| text.contains('.') { \"\" } else { \".0\" }" "|| true { \"\" } else { \".0\" }"
try Ccsds $m "Some(Value::Number(v)) if v.is_nan() => return false," ""
try Ccsds $m "&v.replace(\": \", \":\")" "&v"
try Ccsds $m "if v.is_nan() { out.push_str(\"null\") } else" "if v.is_nan() { out.push_str(\"NaN\") } else"
try Ccsds $m "while digits > 3 && fraction" "while digits > 1 && fraction"
try Ccsds $m "v.iter().map(|v| v / scale), &unit" "v.iter().map(|v| v * 1.0), &unit"
CASES=600
m=src/gnss/rinex.rs
try RinexWriter $m "filter(|t| (0..4).contains(t))" "filter(|t| (0..=4).contains(t))"
try RinexWriter $m "System::Beidou => d.clock_issue = f.integer(2)?, _ => d.fit_interval" "System::Beidou => d.clock_issue = f.real(2)? as i32, _ => d.fit_interval"
try RinexWriter $m "(\"ION ALPHA\" | \"ION BETA\"), 2) => {" "(\"ION ALPHA\" | \"ION BETA\"), 2 | 3) => {"
try RinexWriter $m "integer(57, 2)?);" "integer(56, 3)?);"
try RinexWriter $m "\"BDSBAS\", \"SACCSA\", \"KASS\"" "\"BDSBAS\", \"KASS\""
CASES="30 observations"
m=src/gnss/observation.rs
try GnssFiles $m 'n > 12 || going_on' 'n > 11 || going_on'
try GnssFiles $m "if year >= 80 { year + 1900 }" "if year > 80 { year + 1900 }"
try GnssFiles $m "wanted = rint(factor).max(0.0);
            if (factor - wanted).abs() > 0.01" "wanted = rint(factor);
            if (factor - wanted).abs() > 0.01"
CASES="20 stations,biases"
m=src/gnss/sinex.rs
try GnssFiles $m "date < until.shifted(1.0)" "date <= until.shifted(1.0)"
try GnssFiles $m "entries.iter().rposition(" "entries.iter().position("
try GnssFiles $m "from <= date && (date < until" "from < date && (date < until"
try GnssFiles $m "if year > 50 && year < 100" "if year >= 50 && year < 100"
try GnssFiles $m "[\"m/y\", \"m/yr\"]" "[\"m/y\"]"
CASES=maps
m=src/ionosphere/ionex.rs
try Ionosphere src/time/timeline.rs 'self.spans.drain(self.at + 1..=last);' ''
try Ionosphere $m "40.3e16 / (frequency * frequency) * content" "40.3e16 / frequency / frequency * content"
try Ionosphere $m "if file.slanted { content }" "if false { content }"
try Ionosphere $m "exponent: -1, radius" "exponent: 0, radius"
try Ionosphere $m 'real(line, 2, 6))? * 1000.0' 'real(line, 2, 5))? * 1000.0'
try Ionosphere $m "if i32::try_from(maps.len()) != Ok(header.count) { return Err(Error::new(Orekit::InconsistentNumberOfTecMapsInFile, [maps.len().into(), header.count.into()])); }" ""
try Ionosphere $m " { return how.fail(Error::new(Orekit::NoLatitudeLongitudeBoundariesInIonexHeader, [Part::File])); }
                if self.ends.iter().any(Option::is_none)" ""
CASES=30
m=src/ccsds/token.rs
try Ccsds $m 'if from_xml { return Err(Error::unchecked("empty comment")); }' ""
try Ccsds $m "self.comments.closed |= t.name != \"MESSAGE_ID\";" "self.comments.closed = true;"
try Ccsds $m 'if h.creation_date.is_none() { return Err(missing("CREATION_DATE")); }
        if h.originator.is_none()' "if h.creation_date.is_none()"
m=src/ccsds/xml.rs
try Ccsds $m "\"quot\" => Some('\"'), \"apos\" => Some('\\'')," "\"quot\" => Some('\\''), \"apos\" => Some('\"'),"
try Ccsds $m "map_or((number, 10), |hex| (hex, 16))" "map_or((number, 10), |hex| (hex, 10))"
try Ccsds $m "if comment.contains(\"--\") || comment.ends_with('-')" "if comment.contains(\"--\")"
m=src/ccsds/names.rs
try Ccsds $m "if (88..100).contains(&year) { year + 1900 }" "if (89..100).contains(&year) { year + 1900 }"
try Ccsds $m "(long != year || name.len() == 8)" "true"
try Ccsds $m "|| long == 2020)" ")"
try Ccsds $m "\"FIXED_EARTH\", \"WGS84\"" "\"EARTH_FIXED\", \"WGS84\""
m=src/ccsds/block.rs
try Ccsds $m "[\"YES\", \"NO\", \"N/A\"].into_iter().find(|n| n.eq_ignore_ascii_case(content))" "[\"YES\", \"NO\", \"N/A\"].into_iter().find(|n| *n == content)"
CASES="60 0 ACM"
m=src/ccsds/acm.rs
try Ccsds $m "free(\"MAN_PURPOSE\").closing()" "free(\"MAN_PURPOSE\")"
try Ccsds $m "for number in 1..=sensors.len() as i32" "for number in 1..sensors.len() as i32"
CASES="60 0 AEM"
m=src/ccsds/aem.rs
try Ccsds $m "Key::new(\"QUATERNION_TYPE\", Type::Test(|t| Some(t == \"FIRST\")))" "Key::new(\"QUATERNION_TYPE\", Type::Test(|t| Some(t != \"LAST\")))"
try Ccsds $m "(false, false) => start <= old" "(false, false) => start < old"
try Ccsds $m "if layout.kind == Sort::QuaternionRate { i + 1 } else { i }" "i + 1"
try Ccsds $m "if !rate { 0 } else if with_quaternion { 4 } else { 3 }" "if !rate { 0 } else { 3 }"
try Ccsds $m "\"NUTATION_PHASE\" => (At(6), \"°\")" "\"NUTATION_PHASE\" => (At(5), \"°\")"
CASES=30
m=src/ccsds/names.rs
try Ccsds $m "\"SENSOR\", \"STARTRACKER\", \"TAM\"" "\"SENSOR\", \"STARTRACKERS\", \"TAM\""
try Ccsds $m "\"SEZ_INERTIAL\", \"VNC_ROTATING\"" "\"SEZ_INERTIAL\", \"VNC_ROTATIN\""
CASES=
m=src/orbits.rs
try Kepler $m "(e * e - 1.0).sqrt() * s / (1.0 + e * c)" "((e - 1.0) * (e + 1.0)).sqrt() * s / (1.0 + e * c)"
try Kepler $m "((e + 1.0) / (e - 1.0)).sqrt() * tanh" "((e + 1.0).sqrt() / (e - 1.0).sqrt()) * tanh"
try Kepler $m "let beta = e / (1.0 + ((1.0 - e) * (1.0 + e)).sqrt());" "let beta = e / (1.0 + (1.0 - e * e).sqrt());"
try Kepler $m "let beta = e / (1.0 + (1.0 - e * e).sqrt());" "let beta = e / (1.0 + ((1.0 - e) * (1.0 + e)).sqrt());"
try Kepler $m "let mut x = if m.abs() < 1.0 / 6.0 {" "let mut x = if m.abs() < 1.0 / 5.0 {"
try Kepler $m "let safe = e1 + x * x / 6.0 >= 0.1;" "let safe = e1 + x * x / 6.0 >= 0.099;"
try Kepler $m "term *= square / (d * (d + 1.0));" "term = term * square / (d * (d + 1.0));"
try Kepler $m "l + g * al / cbrt(s * s * s + w * l * (1.5 - (4.0 / 3.0) * g))" "l + g * al / cbrt(s * s * s + w * l * (1.5 - (4.0 / 3.0) * g) * 1.0001)"
try Kepler $m "if s0 / 6.0 + g1 >= 0.5" "if s0 / 6.0 + g1 >= 0.49"
try Kepler $m "let mut term = 2.0 * g * t;" "let mut term = 2.0 * (g * t) * 1.0000000000000002;"
try Kepler $m "(fdd + dee * fddd / 3.0);
        let fd = fd + dee * (fdd + 0.5 * dee * fddd);
        x -= " "(fdd + dee / 3.0 * fddd);
        let fd = fd + dee * (fdd + 0.5 * dee * fddd);
        x -= "
try Kepler $m "let q = A * w / (B - w);" "let q = A * (w / (B - w));"
try Kepler $m "m + e * left.pick(q - PI - m, PI - q - m)" "m + e * left.pick(q - (PI + m), PI - q - m)"
try Kepler $m "if !Lanes::splat(0.1).le(e1 + x * x / 6.0).all()" "if false"
try Kepler $m "if near.any() {" "if near.all() {"
try Elements $m "if e < 0.0 { return Err(negative_eccentricity(e)); }" ""
try Elements $m "fast::log((c + s) / (c - s)) / 2.0" "0.5 * (fast::log(c + s) - fast::log(c - s))"
try Elements $m "(1.0 - m2 / mu_a).sqrt()" "(1.0 - m2 / mu / a).sqrt()"
try Elements $m "let r = p.norm_sq().sqrt();
        let energy" "let r = p.norm_sq().sqrt() * 1.0000000000000002;
        let energy"
try Elements $m "let y = p.dot(momentum.cross(towards_node)) / m2.sqrt();" "let y = p.dot(momentum.cross(towards_node).scale(1.0 / m2.sqrt()));"
try Elements $m "let f = a * (1.0 - e * e);" "let f = a * (1.0 - e) * (1.0 + e);"
try Elements $m "n * k * k / (open * open.sqrt())" "n * k * k / open / open.sqrt()"
try Elements $m "(anomalies[0], n * k / open)" "(anomalies[0], n * (k / open))"
m=src/orbits/argument.rs
try Elements $m "let root = (1.0 - ex * ex - ey * ey).sqrt();
    eccentric" "let root = (1.0 - (ex * ex + ey * ey)).sqrt();
    eccentric"
try Elements $m "let root = (1.0 - ex * ex - ey * ey).sqrt();
    x + 2.0" "let root = (1.0 - (ex * ex + ey * ey)).sqrt();
    x + 2.0"
try Elements $m "if shift.abs() <= 1.0e-11 { return x; }" "if shift.abs() <= 1.0e-9 { return x; }"
try Elements $m "let shift = f0 * f12 / (f1 * f12 - f0 * f2);" "let shift = f0 / (f1 - f0 * f2 / f12);"
try Elements $m "n * (1.0 / (1.0 - ex * c - ey * s))" "n / (1.0 - ex * c - ey * s)"
try Elements $m "(e, sin_cos(e), n * k * k / (open * open.sqrt()))" "(e, sin_cos(e), n * (k * k) / (open * open.sqrt()))"
try Elements $m "let ct = (d * d + e_sin * e_sin) / 2.0;" "let ct = (d * d + e_sin * e_sin) * 0.49999999999999994;"
m=src/orbits/cartesian.rs
try Walker $m "if d.abs() <= 1e-10 { return Ok(x); }" "if d.abs() <= 1e-7 { return Ok(x); }"
try Walker $m "(mu / pow(a, 3.0)).sqrt() * dt" "(mu / a).sqrt() / a * dt"
m=src/orbits/circular.rs
try Elements $m "x + (ey_cos - ex_sin)" "x - ex_sin + ey_cos"
try Elements $m "if (i - PI).abs() < 1.0e-10 { f64::NAN } else { tan(i / 2.0) }" "tan(i / 2.0)"
try Elements $m "let (s, c) = if h == 0.0 { sin_cos(node) } else { (q.hy / h, q.hx / h) };" "let (s, c) = sin_cos(node);"
try Elements $m "let cross = (m1 * m2 / epsilon - 1.0) * k;" "let cross = (m1 * m2 / epsilon) * k - k;"
try Elements $m 'if !(a > 0.0) { return Err(not_closed("CircularOrbit")); }' 'if a < -1.0e9 { return Err(not_closed("CircularOrbit")); }'
try Walker $m "(ex * s - ey * c) * (1.0 / (root + 1.0 - ex * c - ey * s))" "(ex * s - ey * c) / (root + 1.0 - ex * c - ey * s)"
m=src/orbits/equinoctial.rs
try Elements $m "x - ex_sin + ey_cos" "x + (ey_cos - ex_sin)"
try Elements $m "let e_cos = ex * c + ey * s;
        let x" "let e_cos = ey * s + ex * c * 1.0000000000000002;
        let x"
try Elements $m "let beta = 1.0 / (1.0 + (1.0 - (ex2 + ey2)).sqrt());" "let beta = 1.0 / (1.0 + (1.0 - ex2 - ey2).sqrt());"
try Elements $m "-x * dx / mu, ex * d / epsilon" "-x * dx / mu, ex * (d / epsilon)"
try Elements $m "let f = Vector3::new(1.0 - hy2 + hx2," "let f = Vector3::new(1.0 + hx2 - hy2,"
try Elements $m "let d = 1.0 / (1.0 + w.z);
        let (c, s) = ((p.x - d * p.z * w.x) / r," "let d = 1.0 / (1.0 + w.z);
        let (c, s) = ((p.x - p.z * w.x * d) / r,"
m=src/orbits/keplerian_partials.rs
try Elements $m "let t4 = rec * (e * si * cp * rec - v.z * sqrt_a_mu);" "let t4 = rec * (e * (si * cp) * rec - v.z * sqrt_a_mu);"
try Elements $m "let n = 1.0 / (mu * a * open * si * si);" "let n = 1.0 / (mu * a * open * (si * si));"
try Elements $m "-parameter / abs_a * half" "-parameter * half / abs_a"
try Elements $m "let c5 = -1.0 / (r2 * si * si);" "let c5 = -1.0 / (r2 * (si * si));"
m=src/lambert.rs
try Lambert $m "absolute: 1.0e-5" "absolute: 1.0e-6"
try Lambert $m "relative: 1.0e-7" "relative: 1.0e-4"
try Lambert $m "if tau < 0.0 { return" "if tau < -1.0 { return"
try Lambert $m "l.shortest_time(n)? > tau { l.max_revolutions -= 1; }" "l.shortest_time(n)? > tau * 1.01 { l.max_revolutions -= 1; }"
try Lambert $m "tau < tau_min_energy + n as f64 * PI &&" "tau < tau_min_energy + (n as f64 - 0.5) * PI &&"
try Lambert $m "2.5 * t1 / tau * (t1 - tau) /" "2.5 * (t1 / tau) * (t1 - tau) /"
try Lambert $m "x > 0.7745966692414834 && x < 1.1832159566199232" "x > 0.7745966692414834 && x < 1.1"
try Lambert $m "x > 0.7745966692414834 && x < 1.1832159566199232" "x > 0.8 && x < 1.1832159566199232"
try Lambert $m "((psi + turns) / w.abs().sqrt() - x + sigma * y) / w - tau" "((psi + turns) / w.abs().sqrt() - (x - sigma * y)) / w - tau"
try Lambert $m "(d3 * f * f / 6.0)" "(d3 * (f * f) / 6.0)"
try Lambert $m "let mut x = 0.1;" "let mut x = 0.0;"
try Lambert $m "[self.transfer(a.max(b), n, Path::Low), self.transfer(a.min(b), n, Path::High)]" "[self.transfer(a, n, Path::Low), self.transfer(b, n, Path::High)]"
try Lambert $m "8.0 * d1 - 6.0 * self.one_minus_sigma2 * powi(ratio, 5) * x" "8.0 * d1 - 6.0 * self.one_minus_sigma2 * x * powi(ratio, 5)"
m=src/math/vector.rs
try Math $m "if N > 4 {" "if N > 6 {"
try Math $m "let threshold = 0.6 * self.norm();" "let threshold = 0.5 * self.norm();"
try Math $m "if dot.abs() > n * 0.9999" "if dot.abs() > n * 0.999"
try Math $m "return if dot >= 0.0 { a } else { std::f64::consts::PI - a };" "return a;"
m=src/math/rotation.rs
try Math $m "if !(-0.1..=0.1).contains(&q0)" "if !(-0.2..=0.2).contains(&q0)"
try Math $m "let k = s / axis.norm();" "let k = s * (1.0 / axis.norm());"
try Math $m "r.q1 * q0 + r.q0 * q1 + (r.q2 * q3 - r.q3 * q2),
                  r.q2 * q0" "r.q0 * q1 + r.q1 * q0 + (r.q2 * q3 - r.q3 * q2) * 1.0000000000000002,
                  r.q2 * q0"
try Math $m "-r.q3 * q0 + r.q0 * q3 + (r.q1 * q2 - r.q2 * q1)" "-r.q3 * q0 + r.q0 * q3 + r.q1 * q2 - r.q2 * q1"
try LocalFrames $m "if s[0] > -0.19 {" "if s[0] > -0.1 {"
try LocalFrames $m "} else if s[1] > -0.19 {" "} else if s[1] > 0.19 {"
try LocalFrames $m "} else if s[2] > -0.19 {" "} else if s[2] > 0.5 {"
try LocalFrames $m "Self::new(k * d2, k * s1, k * s0, q)" "Self::new(k * d2, k * s0, k * s1, q)"
try LocalFrames $m "Self::new(k * d1, k * s2, q, k * s0)" "Self::new(k * d1, k * s0, q, k * s2)"
m=src/math/scalar.rs
try Attitude $m "dd: T::combine([slope, bend], [a.dd, a.d.square()])" "dd: slope * a.dd + bend * a.d * a.d"
try Attitude $m "* (inverse * square)," "* inverse * square,"
try Attitude $m "* (v * square) }" "* v * square }"
try GnssAttitude $m "self.compose([self.v.acos(), slope, slope * self.v * inverse])" "self.compose([self.v.acos(), slope, slope * inverse * self.v])"
m=src/math/hermite.rs
try Interpolation $m "b0 = from_fn(|k| inv * (b0[k] - self.bottom[p][k]));" "b0 = from_fn(|k| (b0[k] - self.bottom[p][k]) / (x - self.x[p]));"
try Interpolation $m "if j > 0 { c[j] += j as f64 * c[j - 1]; }" "if j > 0 { c[j] += c[j - 1]; }"
try Interpolation $m "if j > 0 { c[j] += j as f64 * c[j - 1]; }" "if j == 1 { c[j] += j as f64 * c[j - 1]; }"
try EarthFrames $m "c = [c[0] * dx, linear_combination([c[1], c[0]], [dx, 1.0])];" "c = [c[0] * dx, c[1] * dx + c[0]];"
m=src/math/matrix.rs
try Interpolation $m "let factor = 1.0 / (diagonal[k] * v[k]);" "let factor = 1.0 / diagonal[k] / v[k];"
try Interpolation $m "for c in row.iter_mut() { *c *= factor; }" "for c in row.iter_mut() { *c /= diagonal[k]; }"
try Interpolation $m "let a = if v[k] > 0.0 { -norm } else { norm };" "let a = if v[k] >= 0.0 { -norm } else { norm };"
try Interpolation $m "diagonal.iter().all(|d| d.abs() > threshold)" "diagonal.iter().all(|d| d.abs() > 1.0e-9)"
try Interpolation $m "sum + row[k] * a[j][k])));
    multiply(a, &half)" "sum + a[j][k] * row[k] * 1.0000000000000002)));
    multiply(a, &half)"
CASES="200 apside,altitude,latitude,elevation"
m=src/math/roots.rs
try Event $m "if age_a >= 2 {
" "if age_a >= 3 {
"
try Event $m "} else if age_b >= 2 {
" "} else if age_b > 2 {
"
try Event $m "(wa * a.1 - wb * (1.0 / 16.0) * b.1)" "(wa * a.1 - wb * (1.0 / 8.0) * b.1)"
try Event $m "if guess > a.0 && guess < b.0 { break Some(guess); }
            if change - from >= to - change" "if guess > a.0 && guess < b.0 { break Some(guess); }
            if change - from > to - change"
try Event $m "if change >= SIZE.div_ceil(2) {
                x.copy_within(1.., 0);
                y.copy_within(1.., 0);
                change -= 1;
            }
        }
        x.copy_within(change..points, change + 1);
        y.copy_within(change..points, change + 1);
        (x[change], y[change]) = (next, value);
        points += 1;
        if value * a.1 <= 0.0" "if change > SIZE.div_ceil(2) {
                x.copy_within(1.., 0);
                y.copy_within(1.., 0);
                change -= 1;
            }
        }
        x.copy_within(change..points, change + 1);
        y.copy_within(change..points, change + 1);
        (x[change], y[change]) = (next, value);
        points += 1;
        if value * a.1 <= 0.0"
try Event $m "if value == 0.0 || value.abs() < accuracy.value { return Ok(((next, value), (next, value))); }
        if points > 2 && to - from != points" "if value == 0.0 || value.abs() < accuracy.value { return Ok(((next, value), (next, value))); }
        if points > 3 && to - from != points"
CASES=
m=src/math/gradient.rs
try ForcePartials $m "let threshold = 0.6 * self.norm().value();" "let threshold = 0.3 * self.norm().value();"
try ForcePartials $m "n.value() * 0.9999" "n.value() * 0.99"
try ForcePartials $m "return if dot.value() >= 0.0 { a }" "return if true { a }"
try ForcePartials $m "self.compose(fast::asin(self.v), 1.0 / (1.0 - self.v * self.v).sqrt())" "self.compose(fast::asin(self.v), (1.0 / (1.0 - self.v * self.v)).sqrt())"
CASES="40 0 CDM"
m=src/ccsds/cdm.rs
try Ccsds $m "number(\"SCREEN_VOLUME_RADIUS\", \"m\")" "number(\"SCREEN_VOLUME_RADIUS\", \"km\")"
try Ccsds $m "&[\"SHAPE\", \"PC\", \"PC_MAX\"]" "&[\"SHAPE\", \"PC\"]"
try Ccsds $m "&[\"RTN\", \"TVN\"]" "&[\"RTN\"]"
try Ccsds $m "number(\"OEB_INT\", \"m\")" "number(\"OEB_INT\", \"km\")"
try Ccsds $m "number(\"CTHR_ZDOT\", \"m²/s³\")" "number(\"CTHR_ZDOT\", \"km²/s³\")"
try Ccsds $m "if shape == Some(\"SPHERE\")" "if shape.is_none()"
try Ccsds $m "relative.present(&[\"SCREEN_PC_THRESHOLD\"])" "Ok(())"
try Ccsds $m "if v.iter().any(|x| x.is_nan()) {" "if v.iter().all(|x| x.is_nan()) {"
CASES="60 0 OCM"
m=src/ccsds/ocm.rs
try Ccsds $m "free(\"SW_INTERP_METHOD\").closing()" "free(\"SW_INTERP_METHOD\")"
try Ccsds $m "== Some(\"HERMITE\") && m.integer(\"INTERPOLATION_DEGREE\") == Some(3)" "== Some(\"HERMITE\")"
try Ccsds $m "\"ORB_REVNUM_BASIS\" if m.get(\"ORB_REVNUM\").is_none() => {}" ""
try Ccsds $m "== Some(\"TIME_AND_ANGLE\");
    out.enter(\"man\"" "!= Some(\"CONTINUOUS\");
    out.enter(\"man\""
try Ccsds $m ".filter(|_| any_trajectory)" ""
CASES="60 0 TDM"
m=src/ccsds/tdm.rs
try Ccsds $m "self.comments.closed = true;
        Ok(true)
    }
}

/// Metres" "Ok(true)
    }
}

/// Metres"
try Ccsds $m "\"observation\" => self.pending = None," "\"observation\" => {}"
CASES="60 0 OMM"
m=src/ccsds/odm.rs
try Ccsds $m "if theory.contains(\"SGP\") || theory.contains(\"SDP\")" "if theory.contains(\"SGP\")"
CASES="60 0 OPM"
try Ccsds $m "if t.name == one && t.kind == Kind::Entry { block.clear(other); }" ""
CASES=30
m=src/ccsds/write.rs
try Ccsds $m "filter(|s| *s >= 1.0e-15 " "filter(|s| *s >= 1.0e-5 "
try Ccsds $m "matches!(block.table.keys[i].kind, Type::Vector(\"1\")) => {" "false => {"
CASES=maps
m=src/ionosphere/ionex.rs
try Ionosphere $m "if real(line, 17, 3)? == 0.0 { self.height" "if true { self.height"
try Ionosphere $m "step >= 0.01 &&" "step >= 1.01 &&"
try Ionosphere $m 'note(dated.windows(2)' 'note(false && dated.windows(2)'
try Ionosphere $m "line.get(start..start + 5)" "line.get(start..line.len().min(start + 5))"
CASES=
m=src/orbits/argument.rs
try Elements $m "let cy = ey * e_sin / root + ex - c * wide;" "let cy = ey * e_sin / root + (ex - c * wide);"
m=src/orbits/cartesian.rs
try Elements $m "let a = r / (2.0 - r * v.norm_sq() / mu);" "let a = 1.0 / (2.0 / r - v.norm_sq() / mu);"
try Elements $m "const LARGEST: f64 = 1.0e3;" "const LARGEST: f64 = 1.0e2;"
try Elements $m "(mu / pow(-a, 3.0)).sqrt() * dt" "(mu / -a).sqrt() / -a * dt"
try Elements $m "(asinh(s) + s0 * (1.0 - c) - c0 * s + mean)" "(asinh(s) + s0 * (1.0 - c) - c0 * s - mean)"
try Elements $m "let g = a * sigma / mu.sqrt() * (1.0 - c)" "let g = size * sigma / mu.sqrt() * (1.0 - c)"
try Elements $m "(1.0 / c - (s0 * s) / c - c0)" "((1.0 - s0 * s) / c - c0)"
m=src/orbits/circular.rs
try Elements $m "2.0 * e_sin * e_sin + 1.0 - e_cos" "2.0 * e_sin * e_sin + (1.0 - e_cos)"
try Elements $m "(1.0 + m1 - (1.0 + a_r) * m2)" "(1.0 + m1 - m2 - a_r * m2)"
try Elements $m "p.scale(2.0 * a_r * a_r2)" "p.scale(2.0 * (a_r * a_r) / r2 * r)"
try Elements $m "let m3 = (u * ey - v * ex) + e_sin * beta * (u * ex + v * ey);" "let m3 = (u * ey - v * ex) + e_sin * (beta * (u * ex + v * ey));"
m=src/orbits/equinoctial.rs
try Elements $m "let d1 = -a * ratio / r3;" "let d1 = -a / r3 * ratio;"
try Elements $m "w.x * w.x + w.y * w.y == 0.0 && w.z < 0.0" "false"
try Elements $m "-c1 * dx * dx - c2 * ey * y + c3 * x * x" "-c1 * dx * dx + c3 * x * x - c2 * ey * y"
m=src/math/vector.rs
try Math $m "if r.is_nan() || r == 0.0 {" "if r.is_nan() {"
m=src/math/rotation.rs
try Math $m "if dot < (2.0e-15 - 1.0) * n" "if dot < (2.0e-12 - 1.0) * n"
try Math $m "if sq == 0.0 { return if vector_op { Vector3::PLUS_I } else { Vector3::MINUS_I }; }" ""
m=src/lambert.rs
try Lambert $m "if normal.z < 0.0" "if normal.z <= 0.0"
m=src/math/scalar.rs
try Utilities $m "if x.v.is_zero() { (-(x / self)).atan() } else { (self / x).atan() }" "(self / x).atan()"
try Utilities $m "self.compose([self.v.atan(), k, self.v * -2.0 * k * k])" "self.compose([self.v.atan(), k, self.v * -2.0 * (k * k)])"
try Utilities $m "        let slope = inverse.sqrt();
        self.compose([self.v.asin()" "        let slope = (-self.v.square() + 1.0).sqrt().inverse();
        self.compose([self.v.asin()"
m=src/math/quaternion.rs
try Utilities $m "let (s, c) = (size * dt * 0.5).sin_cos();" "let (s, c) = (size * (dt * 0.4999999999999999)).sin_cos();"
try Utilities $m "if size.value() == 0.0 { return compose([T::ONE, T::ZERO, T::ZERO, T::ZERO], now); }" "if size.value() == 0.0 { return now; }"
try Utilities $m "(q0 * (a * q0 - b) + s * q) * 2.0 - a" "(q0 * (a * q0 - b) + s * q) * 2.0 - a * 1.0000000000000002"
m=src/math/roots.rs
try Utilities $m "let start = min + 0.5 * (max - min);" "let start = 0.5 * (min + max);"
try Utilities $m "fast::max(a.1.abs(), b.1.abs()) < accuracy.value" "fast::min(a.1.abs(), b.1.abs()) < accuracy.value"
try Utilities $m "a.0.next_up() >= b.0" "false"
try Utilities $m "if value * a.1 <= 0.0 {" "if value * a.1 < 0.0 {"
try Utilities $m "if ends[0] >= ends[1]" "if ends[0] > ends[1]"
m=src/math/gradient.rs
try Utilities $m "self.compose(less * self.v, p * less)" "self.compose(fast::pow(self.v, p), p * less)"
try Utilities $m "let p = fast::powi(self.v, n - 1);" "let p = fast::powi(self.v, n) / self.v;"
CASES="60 0 APM"
m=src/ccsds/apm.rs
try Ccsds $m "same(\"MAN_TOR_Y\", \"MAN_TOR_2\"), same(\"MAN_TOR_Z\", \"MAN_TOR_3\")" "same(\"MAN_TOR_Y\", \"MAN_TOR_3\"), same(\"MAN_TOR_Z\", \"MAN_TOR_2\")"
try Ccsds $m "to_body: forward || block.table.name == SPIN.name" "to_body: forward"
try Ccsds $m "body_rate: kind != Sort::EulerRate || body_rate" "body_rate"
try Ccsds $m "(Some(rates), _) => (e, Sort::EulerDerivative, angles, Some(rates)),
                (_, Some(v)) => (e, Sort::EulerRate, angles, Some(v))," "(_, Some(v)) => (e, Sort::EulerRate, angles, Some(v)),
                (Some(rates), _) => (e, Sort::EulerDerivative, angles, Some(rates)),"
CASES="60 0 ACM"
m=src/ccsds/acm.rs
try Ccsds $m "Key::new(\"CP\", Type::Vector(\"m\")).open()" "Key::new(\"CP\", Type::Vector(\"m\"))"
CASES="60 0 OCM"
m=src/ccsds/ocm.rs
try Ccsds $m "b.frame(frame).is_none_or(" "b.frame(frame).is_some_and("
CASES="30 0"
m=src/ccsds/token.rs
try Ccsds $m "\"MESSAGE_FOR\" if self.format.root != \"cdm\" => return Ok(false)," ""
try Ccsds $m "let content = before.trim_end_matches([' ', '\\t']);" "let content = before.trim_end();"
m=src/ccsds/xml.rs
try Ccsds $m "found.push((name, decode(value)?.replace(['\\t', '\\n'], \" \")));" "found.push((name, decode(value)?.into_owned()));"
try Ccsds $m "raw.replace(\"\\r\\n\", \"\\n\").replace('\\r', \"\\n\").into()" "raw.replace(\"\\r\\n\", \"\\n\").into()"
m=src/ccsds/names.rs
try Ccsds $m "\"GYRO_FRAME\", \"GYRO\", " "\"GYRO\", \"GYRO_FRAME\", "
m=src/ccsds/block.rs
try Ccsds $m "self.notes.closed |= keys[i].exception == self.table.open;" "self.notes.closed |= !keys[i].exception;"
try Ccsds $m "let (row, column) = (i.max(j), i.min(j));" "let (row, column) = (i.min(j), i.max(j));"
try Ccsds $m "c.is_ascii_alphanumeric() || c == b'-' || c == b'_');" "c.is_ascii_alphanumeric() || c == b'-');"
try Ccsds $m "\"yes\" | \"true\" => true, \"no\" | \"false\" => false" "\"yes\" => true, \"no\" => false"
try Ccsds $m "if parts.len() > 1 { while parts.last() == Some(&\"\") { parts.pop(); } }" "if parts.len() > 1 && parts.last() == Some(&\"\") { parts.pop(); }"
CASES=2000
m=src/tessellation/mesh.rs
try Tessellation $m "const TURNS: [[i32; 2]; 4] = [[1, 0], [0, 1], [-1, 0], [0, -1]];" "const TURNS: [[i32; 2]; 4] = [[1, 0], [0, -1], [-1, 0], [0, 1]];"
try Tessellation $m "i16::try_from(index[1]).is_err()" "i8::try_from(index[1]).is_err()"
try Tessellation $m "let radius = position - center;
        let angle = motion.norm() / radius.norm();" "let radius = position - center;
        let angle = motion.norm() / position.norm();"
try Tessellation $m "[center, radius, motion]" "[center, radius, motion.scale(1.0000000000000002)]"
try Tessellation $m "if c != 0 { c -= c.signum(); } else { l -= l.signum(); }" "if l != 0 { l -= l.signum(); } else { c -= c.signum(); }"
try Tessellation $m "let motion = if l != along {" "let motion = if c == across {"
try Tessellation $m "if self.nodes.len() >= other.nodes.len()" "if self.nodes.len() > other.nodes.len()"
try Tessellation $m "if (0..2).any(|k| a[k] == b[k] && b[k] == c[k])" "if (0..1).any(|k| a[k] == b[k] && b[k] == c[k])"
CASES=
m=src/propagation/dp853.rs
try Propagation $m "127.0/195.0" "127.0/194.0"
try Propagation $m "(5, -9.0 / 512.0)" "(5, 9.0 / 512.0)"
try Propagation $m "(0, 116092271.0 / 8848465920.0)" "(0, 116092272.0 / 8848465920.0)"
try Propagation $m "(0, -364463.0 / 1920240.0)" "(0, -364462.0 / 1920240.0)"
m=src/propagation/maneuvers.rs
try Maneuver $m "pub(crate) const G0: f64 = 9.80665;" "pub(crate) const G0: f64 = 9.8066500000000019;"
try Maneuver $m "max(max(v.x.abs(), v.y.abs()), v.z.abs())" "max(v.x.abs(), v.y.abs())"
try Maneuver $m ".abs() + self.gap / 2.0" ".abs() + self.gap"
try Maneuver $m "if inside == 0.0 { inside" "if false { inside"
try Maneuver $m "{ c.0 <= date } else { date < c.0 }" "{ c.0 < date } else { date < c.0 }"
try Maneuver $m "{ c.0 <= date } else { date < c.0 }" "{ c.0 <= date } else { date <= c.0 }"
try Maneuver $m "let sign = if forward { 1.0 } else { -1.0 };" "let sign = 1.0;"
try Maneuver $m "exp(-sign * impulse.cost.of(delta_v) / (G0 * impulse.isp))" "exp(-sign * impulse.cost.of(delta_v) / G0 / impulse.isp)"
try Maneuver $m "(y, kind, Anomaly::Eccentric, &[3, 4]" "(y, kind, Anomaly::Eccentric, &[4]"
try Maneuver $m "new[5] = normalize_angle(new[5], old.angle(compared));" ""
try Maneuver $m ".scale(self.thrust / mass)" ".scale(self.thrust).scale(1.0 / mass)"
try Maneuver $m "-cost.of(vector) / (G0 * isp)" "-cost.of(vector) / G0 / isp"
m=src/propagation/sunlight.rs
try Propagation $m "SUN_RADIUS: f64 = 6.957e8" "SUN_RADIUS: f64 = 6.95e8"
try Propagation $m "const MARGIN: f64 = 1.0e-10;" "const MARGIN: f64 = 1.0e-9;"
try Propagation $m "g - a.sun + T::constant(MARGIN)" "g - a.sun - T::constant(MARGIN)"
CASES="200 eclipse"
try Event $m "if d.value() >= 0.0 { d + root }" "if d.value() > 0.0 { d + root }"
try Event $m "if gamma.value().abs() < f64::MIN_POSITIVE { T::ZERO }" "if gamma.value().abs() < 1.0e-20 { T::ZERO }"
CASES=
m=src/propagation/icgem.rs
try GravityFile $m "[(&part.cos, 1), (&part.sin, 0)]" "[(&part.sin, 0), (&part.cos, 1)]"
m=src/covariance.rs
try Interpolation $m "axes.axes == Axes::Eqw && momentum.x == 0.0" "false && momentum.x == 0.0"
try Interpolation $m "if from == to { return Ok(*covariance); }" ""
m=src/attitude.rs
try Maneuver $m "pointing(q.apply_inverse(earth.below(q.apply(p))), p, v)" "pointing(q.apply_inverse(earth.below(q.apply(p)).scale(1.0 + 1.0e-15)), p, v)"
try Maneuver $m "f.scale(1.0 / Vector3::new(f.x / earth.radius, f.y / earth.radius, f.z / polar).norm())" "f.scale(1.0 / Vector3::new(f.x / earth.radius, f.y / earth.radius, f.z / earth.radius).norm())"
try Maneuver $m "let b = c.cross(sight).normalize();" "let b = c.cross(sight);"
CASES="200 elevation,highest,ground"
m=src/events/measures.rs
try Event src/refraction.rs "e > -2.0 && e < 89.89" "e > -2.1 && e < 89.89"
try Event src/refraction.rs "10.3 / (e + 5.11)" "10.3 / (e + 5.12)"
try Event src/refraction.rs "(pressure / 101000.0) * (283.0 / temperature)" "pressure * 283.0 / (101000.0 * temperature)"
CASES="200 elevation"
try Event $m "points.insert(0, [last[0] - TWO_PI, last[1]]);" "points.insert(0, [last[0] - TWO_PI, first[1]]);"
try Event $m "el0 + (azimuth - az0) * (el1 - el0) / (az1 - az0)" "el0 + (azimuth - az0) / (az1 - az0) * (el1 - el0)"
CASES="200 field"
try Event $m "centre.angle(sight) - half + radius - margin" "centre.angle(sight) - (half + margin) + radius"
CASES="200 longitude,raw,extreme"
try Event $m "if longitude < 0.0 { longitude + 2.0 * PI }" "if longitude < -PI { longitude + 2.0 * PI }"
CASES="200 latitude,longitude"
try Event $m "sign(to - from) * (x - from) * (to - x)" "(x - from) * (to - x)"
CASES="200 time"
try Event $m "fast::min(s.date.since(*from), -s.date.since(*to))" "s.date.since(*from) * -s.date.since(*to)"
CASES="200 longitude,raw"
try Event $m "normalize_angle(atan2(p.y, p.x), *limit) - limit" "atan2(p.y, p.x) - limit"
CASES="200 elevation"
try Event $m "if azimuth < 0.0 { azimuth + TWO_PI }" "if azimuth < 0.0 { azimuth + TWO_PI + 1e-9 }"
CASES="200 eclipse"
try Event $m "a.separation - a.earth + a.sun" "a.separation - (a.earth - a.sun)"
CASES="200 cylindrical"
try Event $m "if along >= 0.0 { p.norm() / radius }" "if along >= 0.0 { p.norm() / radius - 1.0 }"
try Event $m "(p - sun.scale(along)).norm() / radius - 1.0" "(p - sun.scale(along)).norm() - radius"
CASES="200 alignment"
try Event $m "[sin, -cos], [a, b]" "[-sin, cos], [a, b]"
try Event $m "let (low, high) = (-PI - beta, PI - beta);" "let (low, high) = (-PI - beta, FRAC_PI_2 - beta);"
CASES="200 separation,angular"
try Event $m "(s.here() - o).angle(b - o) - angle" "(s.here() - o).angle(b) - angle"
CASES="200 closest"
try Event $m "(p - s.here()).dot(v - s.at.v)" "(p - s.here()).dot(v)"
CASES="200 field"
try Event $m "radius.copysign(if *wholly { 1.0 } else { -1.0 })" "radius"
try Event $m "let radius = asin(radius / sight.norm());" "let radius = radius / sight.norm();"
CASES="200 plane"
try Event $m "s.position(*frame).dot(normal.normalize())" "s.position(*frame).dot(*normal)"
CASES="200 highest,extreme"
try Event $m "z.over((x.square() + y.square() + z.square()).sqrt()).asin().d" "z.over((x.square() + (y.square() + z.square())).sqrt()).asin().d"
CASES="200 eclipse"
m=src/events/moon.rs
try Event $m "-0.0052, 0.0008, 0.0052" "-0.0052, 0.0008, 0.0053"
try Event $m "0.0043, -0.0009, -0.0044" "0.0043, -0.0008, -0.0044"
try Event $m "[239.961, 0.1643573, 0.0, 0.0, 0.0019]" "[239.961, 0.1643573, 0.0, 0.0, 0.0]"
try Event $m "d * (d * -1.4e-12 + 13.17635815) + 38.3213" "d * 13.17635815 + 38.3213"
try Event $m "t * 0.0130 + 66.5392" "t * 0.0131 + 66.5392"
CASES="200 distance,closest,direct,separation"
m=src/events/scene.rs
try Event $m "date.since(model.tle().epoch) / 60.0" "date.since(model.tle().epoch) * (1.0 / 60.0)"
CASES="200 node,plane,elevation"
try Event $m "let (a, b, t) = self.other.get_or_init(|| (from, to, compute()));
                if (*a, *b) == (from, to) { *t } else { compute() }" "let (a, b, t) = self.other.get_or_init(|| (from, to, compute()));
                { let _ = (a, b); *t }"
CASES="200 eclipse"
try Event $m "origin + t.translation" "t.translation"
CASES="200 apside,node,altitude,extreme"
try Event $m "if a > 0.0 { 2.0" "if a > 1.0e8 { 2.0"
CASES="200 altitude,node,latitude"
m=src/events/search.rs
try Event src/events/search.rs "Self::StopIncreasing | Self::StopIncreasingElseRestart if increasing" "Self::StopIncreasing | Self::StopIncreasingElseRestart if !increasing"
CASES=2000
m=src/tessellation/java_map.rs
try Tessellation $m "if x == inner { x = p; root = self.rotate(root, p, left); }" ""
CASES=6000
m=src/math/exact.rs
try Geometry $m "if by > 0 { out[words + i + 1] = x >> (64 - by); }" ""
try Geometry $m "for _ in 0..6 { inverse" "for _ in 0..4 { inverse"
CASES=300000
m=src/math/lanes.rs
try Math $m "if !xa.gt(Self::splat(0.0)).all() { return self.sin_cos_scalar(); }" ""
try Math $m "let b = b + sb + cb * sin_ea + sb * cos_eb + cb * sin_eb;" "let b = b + (sb + cb * sin_ea) + sb * cos_eb + cb * sin_eb;"
try Math $m "(PIO2_LO - xb)" "PIO2_LO"
try Math $m "ar.lt(Self::splat(1e16))" "ar.lt(Self::splat(1e280))"
try Math $m "let yb = yb + eb / za;" "let yb = yb + eb;"
try Math $m "let first = Mask::<W>::from_bool(|i| idx[i] == 0);" "let first = Mask::<W>::from_bool(|i| idx[i] <= 1);"
try Math $m "let lb = -(l - pia + result) + (pib - rb);" "let lb = -(l - pia + result) + pib;"
try Math $m "y.abs() < 10.0" "y.abs() < 1000.0"
CASES=
m=src/propagation/gravity/hessian.rs
try Partials $m "e[k] * u * d1[k]; }" "e[k] * u * d1[k] * (1.0 + 2e-16); }"
try Partials $m "n_r * (n + 1) as f64 / r" "n_r * ((n + 1) as f64 / r)"
try Partials $m "h[3] = h[3] * u - m * m * (s * a[1] + o * a[0]);" "h[3] = h[3] * u - m * (m * (s * a[1] + o * a[0]));"
try Partials $m "if row.m <= self.order {" "if row.m < self.order || self.order == 0 {"
try Partials $m "g[2] * (2.0 * rho * zr3 / r)" "g[2] * (2.0 * rho * zr3) / r"
try Partials $m "[x * z / (rho * r2), y * z / (rho * r2), -rho / r2]" "[x * z / rho / r2, y * z / (rho * r2), -rho / r2]"
try Partials $m "let k = 3.0 * rho2 + z2;" "let k = 2.0 * rho2 + r2;"
m=src/propagation/partials/air.rs
try ForcePartials $m "at(fixed + e) - v" "v - at(fixed - e)"
try ForcePartials $m "slopes[0] * e.x + slopes[1] * e.y + slopes[2] * e.z" "slopes[0] * e.x + (slopes[1] * e.y + slopes[2] * e.z)"
try ForcePartials $m "-of(AXES[i - 3])" "of(AXES[i - 3])"
m=src/propagation/variables.rs
try Partials $m "*sum += d.x * a.x + d.y * a.y + d.z * a.z;" "*sum += a.x * d.x + (a.y * d.y + a.z * d.z);"
m=src/propagation/mod.rs
try Propagation $m "let k = -self.mu / (r2 * r2.sqrt());" "let k = -self.mu / r2 / r2.sqrt();"
try Propagation $m "-gm / (r2_earth * r2_earth.sqrt())" "-(gm / r2_earth / r2_earth.sqrt())"
try Maneuver $m "if self.burns && y[6] <= 0.0 { self.reason.get_or_insert_with(|| no_mass(y[6])); self.ends(Fault::State); return [f64::NAN; 7]; }" ""
m=src/forces/mod.rs
try Force $m "Self::OnlyJ2 { .. } | Self::Air { .. } => true" "Self::OnlyJ2 { .. } => false, Self::Air { .. } => true"
try Force $m "Self::Rediffused(r) => r.craft.turns()," "Self::Rediffused(_) => false,"
try Force $m "Self::Engine(e) => e.attitude.as_ref().is_some_and(looks_down)" "Self::Engine(_) => false"
try Force $m "Attitude::Nadir(_) | Attitude::Centre(_)" "Attitude::Centre(_)"
try Force src/forces/drag.rs "self.shapes.values().flatten().any(|s| s.hull.turns())" "self.shapes.values().flatten().all(|s| s.hull.turns())"
CASES=12
m=src/propagation/dp853.rs
try Propagation $m "4.0/13.0," "4.0/13.1,"
try Propagation $m "1.0/10.0, 1.0/5.0, 7.0/9.0" "1.0/10.0, 1.0/5.0, 7.0/10.0"
try Propagation $m "-126493.0 / 1421424.0" "-126494.0 / 1421424.0"
try Propagation $m "-1262172375.0 / 8429834.0" "-1262172374.0 / 8429834.0"
try Propagation $m "98350000.0 / 5419179.0" "98350000.0 / 5419178.0"
CASES="0 0"
m=src/ccsds/ocm.rs
try Ccsds $m "integer(\"ORB_REVNUM_BASIS\").open()" "integer(\"ORB_REVNUM_BASIS\")"
try Ccsds $m "number(\"SEDR\", \"W/kg\")" "number(\"SEDR\", \"1\")"
try Ccsds $m "d.require(&[\"OD_ID\", \"OD_METHOD\", \"OD_EPOCH\"])?" "d.require(&[\"OD_ID\", \"OD_EPOCH\"])?"
m=src/ccsds/cdm.rs
try Ccsds $m "number(\"AREA_PC_MAX\", \"m²\").open()" "number(\"AREA_PC_MAX\", \"m²\")"
try Ccsds $m "number(\"CSCALE_FACTOR_MAX\", \"1\").open()" "number(\"CSCALE_FACTOR_MAX\", \"1\")"
try Ccsds $m 'if n == PARAMETER && t.name == "COV_CONFIDENCE_METHOD" && t.kind == Kind::Entry { block.present(&["COV_CONFIDENCE"])?; }' ""
CASES="60 0 OCM"
m=src/ccsds/ocm.rs
try Ccsds $m "&[\"°\", \"km/√s\", \"km/√s\", \"km²/s\", \"km/√s\", \"km/√s\"]" "&[\"°\", \"km/√s\", \"km/√s\", \"km²/s\", \"km/√s\", \"km/s\"]"
try Ccsds src/units.rs "abs_diff(other.scale.to_bits()) <= 1" "abs_diff(other.scale.to_bits()) <= 0"
m=src/units.rs
try Ccsds $m "if terms.iter().any(|t| (t.scale - f64::from(t.scale.round_ties_even() as i32)).abs() > 1.0e-12) { return None; }" ""
CASES="300 icgem"
m=src/propagation/icgem.rs
try GravityFile $m 's.to_uppercase().replace('"'"'D'"'"', "E")' 's.replace('"'"'D'"'"', "E")'
try GravityFile $m "} else { 43200 };" "} else { 0 };"
try GravityFile $m "if *version > 2.0 { return None; }" ""
try GravityFile $m '"CALIBRATED_AND_FORMAL" => 4' '"CALIBRATED_AND_FORMAL" => 2'
try GravityFile $m "< 5 { return None; }" "{ return None; }"
try GravityFile $m "cs.map(|x| x / JULIAN_YEAR)" "cs.map(|x| x * (1.0 / JULIAN_YEAR))"
try GravityFile $m ".abs_diff(rate.to_bits()) <= 1" ".abs_diff(rate.to_bits()) <= 2"
try GravityFile $m ".abs_diff(rate.to_bits()) <= 1" ".abs_diff(rate.to_bits()) <= 0"
CASES="1000 sha-f"
m=src/propagation/icgem/formats.rs
try GravityFile $m "found.saturating_add(1)" "found.saturating_add(9)"
CASES=
m=src/propagation/maneuvers.rs
try Maneuver $m "(y, kind, Anomaly::True, &[4]" "(y, kind, Anomaly::True, &[]"
CASES=light
m=src/propagation/sunlight.rs
try Partials $m "lit_fraction(angles) * REFERENCE / r2 / r2.sqrt()" "lit_fraction(angles) * REFERENCE / (r2 * r2.sqrt())"
CASES="0 0 OMM"
m=src/ccsds/odm.rs
try Ccsds $m "Some(0 | 3) =>" "Some(0) =>"
try Ccsds $m "is_none_or(|v| v < 0)" "is_none_or(|v| v <= 0)"
CASES="0 0 OPM"
try Ccsds $m "number(\"Z_DDOT\", \"km/s²\")" "number(\"Z_DDOT\", \"m/s²\")"
CASES="0 0 TDM"
m=src/ccsds/tdm.rs
try Ccsds $m "b' ' | b'_' | b'\\t'..=b'\\r'" "b' ' | b'\\t'..=b'\\r'"
CASES="0 0"
m=src/ccsds/odm.rs
try Ccsds $m "Some(v) => v.1 = value, None" "Some(_) => {} None"
CASES="60 0 OCM"
m=src/ccsds/write.rs
try Ccsds $m "if u.is_empty() || u == \"n/a\" { \"n/a\".into() }" "if u.is_empty() || u == \"n/a\" { \"1\".into() }"
CASES=
m=src/math/tables.rs
try Math $m "[0x0017c8ab40000000, 0x800000001d773655]" "[0x0017c8ab40000001, 0x800000001d773655]"
try Math $m "[0x003029ae00000000, 0x80000000772f6aa1]" "[0x003029ae00000001, 0x80000000772f6aa1]"
try Math $m "[0x3fd78b5640000000, 0xbe43a6219072a291]" "[0x3fd78b5640000000, 0xbe43b6219072a291]"
try Math $m "[0x401d8e64c0000000, 0xbe7cac8948cf3170]" "[0x401d8e64c0000001, 0xbe7cac8948cf3170]"
try Math $m "[0x5ff1d613c0000000, 0xde2eaff94f91a430]" "[0x5ff1d613c0000000, 0xde2ebff94f91a430]"
try Math $m "[0x7fc586f6c0000000, 0xfdfb3e61e9375ec0]" "[0x7fc586f6c0000000, 0xfdfb2e61e9375ec0]"
try Math $m "[0x7fdd422d40000000, 0xfe541a2365322caa]" "[0x7fdd422d40000001, 0xfe541a2365322caa]"
try Math $m "[0x3ff0040080000000, 0x3de556aabbbc71ce]" "[0x3ff0040080000001, 0x3de556aabbbc71ce]"
try Math $m "[0x3ff0080200000000, 0x3e1558004449f507]" "[0x3ff0080200000000, 0x3e1548004449f507]"
try Math $m "[0x3ffa67c2c0000000, 0xbe74638e3c7b845a]" "[0x3ffa67c2c0000000, 0xbe74738e3c7b845a]"
try Math $m "[0x4005b99b80000000, 0xbe73492f90ae1a18]" "[0x4005b99b80000001, 0xbe73492f90ae1a18]"
try Math $m "[0x4005bf0a80000000, 0x3e7628aed2a62c99]" "[0x4005bf0a80000000, 0x3e7638aed2a62c99]"
try Math $m "[0x3f4ffc00c0000000, 0xbdc5754ef043fb30]" "[0x3f4ffc00c0000001, 0xbdc5754ef043fb30]"
try Math $m "[0x3f5ff802c0000000, 0xbdd654ef19875872]" "[0x3f5ff802c0000000, 0xbdd644ef19875872]"
try Math $m "[0x3f67f70480000000, 0xbdb433e12cbb14c0]" "[0x3f67f70480000000, 0xbdb423e12cbb14c0]"
try Math $m "[0x3fd9f32400000000, 0xbe534067b40d4972]" "[0x3fd9f32400000001, 0xbe534067b40d4972]"
try Math $m "[0x3fe6264200000000, 0xbe23078bd0f20710]" "[0x3fe6264200000000, 0xbe23178bd0f20710]"
try Math $m "[0x3fe62a42c0000000, 0xbe20b1be62caa3b0]" "[0x3fe62a42c0000000, 0xbe20a1be62caa3b0]"
m=src/covariance.rs
try Partials $m "if from == to { return Ok(*covariance); }" ""
try Partials $m ".inverse().then(&at.transform(to)?).jacobian()" ".then(&at.transform(to)?).jacobian()"
CASES="60 0"
m=src/ccsds/ndm.rs
try Ccsds $m '{ return Err(Error::unchecked(format!("line {}: empty comment", t.line))); }
                    if !ndm.messages.is_empty() { return' "{ return"
try Ccsds $m "ndm.comments.push(normalized(t.content));" "ndm.comments.push(t.content.into());"
try Ccsds $m "&& ROOTS.contains(&name)" "&& ROOTS[..9].contains(&name)"
try Ccsds $m 'Ocm::read(bytes, times, defaults.mu, how)' 'Ocm::read(bytes, times, f64::NAN, how)'
try Ccsds $m "        out.comments(&self.comments);
        self.messages" "        self.messages"
m=src/ccsds/dump.rs
try Ccsds $m "if !value.is_nan() { self.line(key, 'n', &bits(value)); }" "self.line(key, 'n', &bits(value));"
try Ccsds $m "(\"MESSAGE_ID\", &h.message_id)" "(\"MESSAGE_ID\", &h.message_for)"
CASES=
m=src/math/eigen.rs
try ThreeBody $m "((a * q + b) / size, (b * q - a) / size)" "((a * q + b) / size, (b * q + a) / size)"
try ThreeBody $m "((b * q + a) / size, (b - a * q) / size)" "((a + b * q) / size, (b - q * a) / size * (1.0 + f64::EPSILON))"
try ThreeBody $m "let half = 0.5 * (t[i][i] - x);" "let half = 0.5 * (x - t[i][i]);"
try ThreeBody $m "x + half, im: z }, Complex { re: x + half, im: -z }" "x + half, im: -z }, Complex { re: x + half, im: z }"
try ThreeBody $m "let g = if u[m] > 0.0 { -square.sqrt() } else { square.sqrt() };" "let g = -square.sqrt();"
try ThreeBody $m "(m..N).rev().fold(0.0, |f, i| f + u[i] * h[i][j]) / square" "(m..N).fold(0.0, |f, i| f + u[i] * h[i][j]) / square"
try ThreeBody $m "(m..N).fold(0.0, |g, i| g + u[i] * p[i][j]) / u[m] / h[m][m - 1]" "(m..N).fold(0.0, |g, i| g + u[i] * p[i][j]) / (u[m] * h[m][m - 1])"
try ThreeBody $m "for i in 2..N { h[i][..i - 1].fill(0.0); }" ""
try ThreeBody $m "t[i][i.saturating_sub(1)..]" "t[i][i..]"
try ThreeBody $m "if s == 0.0 { norm } else { s }" "s"
try ThreeBody $m "let z = if half >= 0.0 { half + root } else { half - root };" "let z = half + root;"
try ThreeBody $m "if iteration == 10 {" "if iteration == 11 {"
try ThreeBody $m "-0.4375 * s * s" "-0.4375 * (s + s)"
try ThreeBody $m "if a < epsilon * b { break start; }" ""
CASES="150 region,footprint"
m=src/math/third.rs
try Event $m "3.0 * f[2] * x * y" "2.0 * f[2] * x * y"
try Event $m "self.compose([c, -s, -c, s])" "self.compose([c, -s, -c, -s])"
CASES="450 footprint"
try Event $m "norms.0[0] * 0.9999" "norms.0[0] * 0.99995"
CASES=
m=src/propagation/normalization.rs
try Utilities $m "((n - m + 1) * (n + m)) as f64" "((n + m) * (n - m)).max(1) as f64"
CASES="300 closest"
m=src/events/scene.rs
try Event $m "(Frame::Gcrf, Frame::Teme) => (*self.teme_spin()).into()," ""
CASES=covariances
m=src/covariance.rs
try Partials $m "if self.acceleration.norm_sq() == 0.0 { p.scale(-mu / (r2 * r2.sqrt())) }" "if false { p.scale(-mu / (r2 * r2.sqrt())) }"
CASES=
m=src/orbits/keplerian_partials.rs
try Elements $m "let re2 = r2 * e * e;" "let re2 = r2 * (e * e);"
m=src/math/roots.rs
try Utilities $m "1i32.wrapping_shl(p).wrapping_sub(1) as f64" "2f64.powi(p as i32) - 1.0"
m=src/refraction.rs
try Magnetic $m "if !(e > -2.0 && e < 89.89)" "if !(e > -1.9 && e < 89.89)"
try Magnetic $m "e < 89.89" "e < 89.8"
try Magnetic $m "1.02 / tan(to_radians(e + 10.3 / (e + 5.11))) / 60.0" "1.02 / (tan(to_radians(e + 10.3 / (e + 5.11))) * 60.0)"
try Magnetic $m "if elevation < lowest => at_lowest" "if elevation < lowest - 1e-3 => at_lowest"
try Magnetic $m "D * 1.728 + (D * 0.5411 + D * 0.03723 * e) * e" "D * 1.728 + D * 0.5411 * e + D * 0.03723 * e * e"
try Magnetic $m "D * 0.011380 / KM" "D * 0.011381 / KM"
try Magnetic $m "0.5 * (3.0 - 5f64.sqrt())" "0.381966"
try Magnetic $m "relative * x.abs() + absolute" "relative * x.abs()"
try Magnetic $m "-PI / 30.0, PI / 4.0, 1e-5" "-PI / 30.0, PI / 2.0, 1e-5"
CASES="60 0 ACM"
m=src/ccsds/acm.rs
try Ccsds $m "(true, true) => start >= old" "(true, true) => start > old"
CASES="60 0"
m=src/ccsds/xml.rs
try Ccsds $m "if self.typed || self.started" "if self.started"
CASES=
m=src/frames/dual.rs
try MovingFrames $m "(Self { v: s, d: c * self.d }, Self { v: c, d: -s * self.d })" "(Self { v: s, d: c * self.d }, Self { v: c, d: s * self.d })"
try EarthFrames $m "let (s, c) = (angle * 0.5).sin_cos();" "let (s, c) = (angle * 0.5000000000000001).sin_cos();"
try EarthFrames $m "r1 * q0 + r0 * q1 + (r2 * q3 - r3 * q2)" "r0 * q1 + r1 * q0 + (r2 * q3 - r3 * q2) + r1 * 1e-17"
try EarthFrames $m "2.0 * linear_combination([-q3, q2, -q1, q0], d)" "2.0 * linear_combination([-q3, q2, q1, q0], d)"
m=src/frames/equinox.rs
try EarthFrames $m "-0.041775 * ARCSEC" "-0.041774 * ARCSEC"
try EarthFrames $m "-0.0068192 * ARCSEC" "0.0068192 * ARCSEC"
try EarthFrames $m "-0.0146 * ARCSEC" "-0.01460 * ARCSEC * 1.0000001"
try EarthFrames $m "sin(84381.448 * ARCSEC)" "sin(84381.406 * ARCSEC)"
try EarthFrames $m "DualRotation::about(3, -psi).then(DualRotation::about(1, -omega)" "DualRotation::about(3, -psi).then(DualRotation::about(1, omega)"
try EarthFrames $m "-(mean + epsilon)" "-mean - epsilon * 1.0000000001"
try Ground $m "centuries(date, true)).after(gcrf_to_eme2000())" "centuries(date, false)).after(gcrf_to_eme2000())"
m=src/lof.rs
try Lof $m "Axes::LvlhCcsds, \"VVLH\" => Axes::Vvlh" "Axes::LvlhCcsds, \"VVLH\" => Axes::Lvlh"
try Lof $m ".scale(1.0 / p.norm_sq()) }" ".scale(1.0 / (p.norm() * p.norm())) }"
try Lof $m "Transform { translation: -p, velocity: -v, spin }" "Transform { translation: -p, velocity: v, spin }"
try Lof $m "velocity: Vector3::ZERO, spin: Spin { rotation: self.rotation(p, v), rate: Vector3::ZERO }" "velocity: -v, spin: Spin { rotation: self.rotation(p, v), rate: Vector3::ZERO }"
try Attitude $m "-3.0 * (p.dot(v) / r2)" "-3.0 * p.dot(v) / r2"
try Attitude $m "-(a.norm() / r2.sqrt())" "-(a.norm() / p.norm()) * 1.0000000000000002"
try Lof $m "Self { v, d: self.d / (2.0 * v) }" "Self { v, d: self.d * (0.5 / v) }"
try Lof $m "Self { v, d: -self.d * (v * v) }" "Self { v, d: -self.d * v * v }"
try Lof $m "Axes::LvlhCcsds | Axes::Vvlh => (unit(2, -1.0), unit(1, -1.0))" "Axes::LvlhCcsds | Axes::Vvlh => (unit(2, -1.0), unit(1, 1.0))"
try Lof $m "Axes::Ntw => (unit(1, 1.0), unit(2, 1.0))" "Axes::Ntw => (unit(1, 1.0), unit(2, -1.0))"
try Lof $m "Axes::Ned => (unit(2, -1.0), unit(1, 1.0))" "Axes::Ned => (unit(2, 1.0), unit(1, 1.0))"
try Lof $m "Axes::Enu => (unit(2, 1.0), unit(0, 1.0))" "Axes::Enu => (unit(2, 1.0), unit(1, 1.0))"
try Lof $m "let s = x[0] + y[1] + z[2];
    if s.value() > -0.19 {" "let s = x[0] + y[1] + z[2];
    if s.value() > -0.191 {"
try Lof $m "let s = x[0] - y[1] - z[2];
    if s.value() > -0.19 {" "let s = x[0] - y[1] - z[2];
    if s.value() > -0.189 {"
try Lof $m "let s = y[1] - x[0] - z[2];
    if s.value() > -0.19 {" "let s = y[1] - x[0] - z[2];
    if s.value() > -0.2 {"
try Lof $m "k * (z[1] + y[2]), q]" "k * (z[1] - y[2]), q]"
try Lof $m "large(z[2] - x[0] - y[1])" "large(z[2] - (x[0] + y[1]))"
CASES="200 field"
m=src/frames/dual.rs
try Event $m "1.0 / (1.0 + self.v * self.v)" "1.0 / (1.0 - self.v * self.v)"
try Event $m "half + half - a" "half + (half - a)"
m=src/frames/varying.rs
try Event $m "Dual::polynomial(C.arguments()[4], tc)" "Dual::polynomial(C.arguments()[3], tc)"
try Event $m "n.psi * cos + resolution_c7(date, node)" "n.psi * cos - resolution_c7(date, node)"
try Event $m "(xr * cos, xr * sin, y * cos, y * sin)" "(xr * cos, xr * sin, y * cos, -y * sin)"
try Event $m "tc * -S_PRIME_RATE" "tc * S_PRIME_RATE"
try Event $m "TWO_PI * 0.7790572732640, d: ERA_1B + ERA_1A" "TWO_PI * 0.7790572732640, d: ERA_1B"
try Event $m "(rest + whole) * ERA_1B + rest * ERA_1A" "(rest + whole) * ERA_1B + (rest + whole) * ERA_1A"
try Event $m "DualRotation::about(1, py).then(DualRotation::about(2, px)" "DualRotation::about(2, px).then(DualRotation::about(1, py)"
unset CASES
m=src/propagation/partials/whole.rs
try BurnPartials $m "from_fn(|i| if i < 6 && j < 6 { jacobian[i][j] }" "from_fn(|i| if i < 6 && j < 6 { jacobian[j][i] }"
try BurnPartials $m "&mut rows, f64::MIN_POSITIVE) { return None; }" "&mut crate::math::matrix::identity(d), f64::MIN_POSITIVE) { return None; }"
try BurnPartials $m "columns: found, jacobian" "columns: vec![0.0; d * count], jacobian"
try BurnPartials $m "if forward { f.t <= t &&" "if forward { f.t < t &&"
try BurnPartials $m "if forward { f.t <= t &&" "if forward { f.date <= date &&"
try BurnPartials $m "else { date < f.date }" "else { date <= f.date }"
try BurnPartials $m "effect[i] += y[from + i] * f.flow" "effect[i] -= y[from + i] * f.flow"
try BurnPartials $m "&& (has(Limit::Median) || has(Limit::Duration))" "&& has(Limit::Median)"
try BurnPartials $m "from_fn(|i| a[i] + b[i])" "from_fn(|i| 0.5 * (a[i] + b[i]))"
try BurnPartials $m "from_fn(|i| 0.5 * (b[i] - a[i]))" "from_fn(|i| b[i] - a[i])"
try BurnPartials $m "filter(|e| e.starts == forward)" "filter(|e| e.starts != forward)"
try BurnPartials $m "slope[6] += self.partials.flow[k];" ""
try BurnPartials $m ".chain((self.first..self.last).step_by(d).map(|c| (c, 1)))" ""
try BurnPartials $m "fold(e.burner.acceleration(forces, date, &state, &mut motion.work), |sum, a| sum + a)" "fold(e.burner.acceleration(forces, date, &state, &mut motion.work), |sum, _| sum)"
try BurnPartials $m "let ratio = -1.0 / state[6];" "let ratio = 1.0 / state[6];"
try BurnPartials $m "let sign = if forward == starts { -1.0 } else { 1.0 };" "let sign = if starts { -1.0 } else { 1.0 };"
try BurnPartials $m "&mut change[..d], 1.0e-10)" "&mut change[..d], 1.0e-2)"
try BurnPartials $m "for (o, m) in out.iter_mut().zip(mass) { *o += f * m; }" "for (o, m) in out.iter_mut().zip(mass) { *o -= f * m; }"
try BurnPartials $m "let dt = if starts { 2.0 } else { -2.0 } * threshold;" "let dt = if starts { 1.0 } else { -1.0 } * threshold;"
try BurnPartials $m "let seen = if own.is_some() { then } else { then.shifted(0.0).ok()? };" "let seen = then;"
try BurnPartials $m "v.x, v.y, v.z, mass + dt * lost]" "v.x, v.y, v.z, mass]"
try BurnPartials $m "work)?.shifted(dt).rotation)" "work)?.rotation)"
try BurnPartials $m "Spin { rotation: earth.turning_to_itrf(false, date).now(), ..forces.to_earth_fixed(earth, date, work) }" "forces.to_earth_fixed(earth, date, work)"
try BurnPartials $m "m.forces.iter().position(which)" "m.forces.iter().rposition(which)"
try BurnPartials $m "motion.work.turning = true;" ""
try BurnPartials src/propagation/maneuvers.rs "if whole && plain =>" "if whole =>"
try BurnPartials $m "if jacobian.is_some() { turned(&y[7..7 + d * d], d, &mut out); } else { out.extend_from_slice(&y[7..7 + d * d]); }" "turned(&y[7..7 + d * d], d, &mut out);"
try BurnPartials $m "Some(first) => Some(first.jacobian)" "Some(_) => Some(variables.jacobian(orbit(y), mu)?)"
try BurnPartials $m "let own = self.own(forces).map(|(law, earth)| forces.attitude(law, true," "let own = self.own(forces).map(|(law, earth)| forces.attitude(law, false,"
try BurnPartials src/propagation/ode.rs "self.y1[..controlled].iter()" "self.y1.iter()"
try BurnPartials src/ffi.rs "&& (given.is_none() || result.is_ok())" ""
try BurnPartials src/propagation/partials/forces.rs "_ => self.add_varied::<{ 6 + super::whole::MOST }>(i, force, s, attitude, ground, seasons)," "_ => {}"
try BurnPartials src/propagation/partials/forces.rs "if e.has(force, *p) { self.flow[k]" "if !matches!(p, Parameter::Timing(..)) { self.flow[k]"
try BurnPartials src/propagation/partials/forces.rs "if e.has(force, *p) { self.flow[k]" "if e.has(force, *p) && !flow.d[6 + k].is_nan() { self.flow[k]"
try BurnPartials src/propagation/partials/forces.rs "let formulas = self.with_mass && [" "let formulas = !self.with_mass && ["
try BurnEstimation $m "if forward != (end >= date) { for e in &mut plan.edges { e.found = None; } }" ""
try BurnEstimation $m "_ => out.extend([0.0; 6])," "_ => out.extend_from_slice(&self.by_date(column, time, forward, slope)[..6]),"
try BurnEstimation src/estimation/timings.rs "Guess { limits: [0.0, f64::INFINITY], ..Guess::new(stop.since(start), 1.0) }" "Guess::new(stop.since(start), 1.0)"
try BurnEstimation src/estimation/batch.rs "self.timings.set(k, s.model.parameters, &coefficients);" ""
try BurnEstimation src/estimation/filter.rs "self.timings.set(k, s.model.parameters, &places.coefficients(k, &values)); }
        self.parameters" "let _ = (k, s); }
        self.parameters"
try BurnEstimation $m "&& !(before && f.t == t)" ""
try BurnEstimation $m "plan.shown = super::shown(date, wanted, &times, forward);" "plan.shown = vec![false; wanted.len()];"
try BurnEstimation src/propagation/maneuvers.rs "Self { start, stop, ..self }" "Self { start, stop, first: [start, stop], ..self }"
try BurnEstimation src/estimation.rs "named.burn_between(burner, driven.dates());" "let _ = burner; let _ = driven;"
# burns of several satellites, also of the same name
try SeveralEstimation src/estimation/timings.rs "find(|b| fit && same(b))" "find(|_| false)"
try SeveralEstimation src/estimation/timings.rs "find(|b| fit && same(b))" "find(|b| same(b))"
try SeveralEstimation src/estimation/timings.rs "position(|b| b.satellite == satellite && b.burner == burner)" "position(|b| b.burner == burner)"
try SeveralEstimation src/estimation/timings.rs "filter(move |b| b.satellite == satellite)" "filter(move |b| b.satellite == satellite && satellite == 0)"
try SeveralEstimation src/events/driven.rs "for d in all.iter_mut() { d.put(other, moved); }" "all[i].put(other, moved);"
try SeveralEstimation src/events/driven.rs "for i in 0..all.len() { Self::set_one(all, i, limit, value); }" "for i in 0..all.len().min(1) { Self::set_one(all, i, limit, value); }"
try SeveralEstimation src/estimation/filter.rs "for (k, s) in sought.iter().enumerate() { timings.set(k, s.model.parameters, &places.coefficients(k, &start)); }" ""
CASES=
m=src/geodetic.rs
try Attitude $m "const THRESHOLD: f64 = 1.0e-4;" "const THRESHOLD: f64 = 1.1e-4;"
try Attitude $m "let accuracy = 1.0e-14 * a;" "let accuracy = 1.0e-13 * a;"
try Attitude $m "csncn * 1.5 * (" "csncn * 1.500001 * ("
try Attitude $m "sn.over(cc).atan().copysign(z.value())" "sn.over(cc).atan()"
m=src/attitude/sequence.rs
try Attitude $m "self.later.iter().rev().find(|p| p.0 <= date)" "self.later.iter().rev().find(|p| p.0 < date)"
try Attitude $m "if date < range[0] => law(laws[0], date)" "if date < range[0] => law(laws[1], date)"
try Attitude $m "!forward && s.past != s.future { d.measure" "!forward && s.past > s.future { d.measure"
try Attitude $m "if event.increasing { s.increasing } else { s.decreasing }" "if event.increasing { s.decreasing } else { s.increasing }"
try Attitude $m "if !wanted || s.past == s.future && s.duration != 0.0 || line.phase(date)" "if !wanted || line.phase(date)"
try Attitude $m "line.phase(date) != Phase::Law(if forward { s.past } else { s.future })" "false"
try Attitude $m "[(self.dates)(s.past, start), (self.dates)(s.future, end)]" "[start, end]"
try Attitude $m "if forward { [dates[0], end] } else { [start, dates[1]] }" "dates"
try Attitude $m "range[1].since(range[0]);
            if window < s.detector.threshold" "range[1].since(range[0]);
            if window <= 0.0"
try Attitude $m "if s.duration == 0.0 { d.response = Response::Restart; }" "if s.duration == 0.0 { }"
try Attitude $m "[(start, turn), (end, line.first)]" "[(start, turn), (end, Phase::Law(s.past))]"
try Attitude $m "!(1..=3).contains(&s.conditions)" "!(1..=4).contains(&s.conditions)"
m=src/attitude/free.rs
try Attitude $m "if a1.cross(a2).dot(a3) > 0.0 { n3 } else { -n3 }" "n3"
try Attitude $m "if sorted[0].0 > sorted[1].0 { sorted = swap12(sorted); }
        if sorted[1].0" "if sorted[0].0 >= sorted[1].0 { sorted = swap12(sorted); }
        if sorted[1].0"
try Attitude $m "if sorted[1].0 > sorted[2].0 { sorted = swap23(sorted); }" "if sorted[1].0 >= sorted[2].0 { sorted = swap23(sorted); }"
try Attitude $m "separatrix < sorted[1].0" "separatrix <= sorted[1].0"
try Attitude $m "(i32 * (m2 - energy * i1) / (i1 * i2 * i3)).sqrt()" "(i32 * (m2 - energy * i1) / (i1 * (i2 * i3))).sqrt()"
try Attitude $m "if clockwise { -rate.z } else { rate.z }" "rate.z"
try Attitude $m "if rate.x >= 0.0 { -t / time_scale } else { t / time_scale - 0.5 * period }" "if rate.x >= 0.0 { -t / time_scale } else { t / time_scale + 0.5 * period }"
try Attitude $m "if rate.y >= 0.0 { -t / time_scale } else { t / time_scale }" "-t / time_scale"
try Attitude $m "min: (1.0e-6 * period).abs()" "min: 1.0e-6 * period"
try Attitude $m "absolute: [slope * period * 1.0e-13]" "absolute: [(slope * period * 1.0e-13).abs()]"
try Attitude $m "max: (1.0e-2 * period).abs()" "max: (2.0e-2 * period).abs()"
try Attitude $m "if self.period > 0.0 { t > s.t1 } else { t < s.t1 }" "t > s.t1"
try Attitude $m "s1 * t * v.cn * v.dn, s2 * t * -v.sn * v.dn" "s1 * t * -v.sn * v.dn, s2 * t * v.cn * v.dn"
try Attitude $m "s3 * t * -self.jacobi.m * v.sn * v.cn" "s3 * t * -(self.jacobi.m * v.sn) * v.cn"
try Attitude $m "(dt / self.period).floor() as i32 as f64" "(dt / self.period).trunc()"
try Attitude $m "self.slope * dt + (periods * self.per_period + self.integral(dt - periods * self.period))" "self.slope * dt + periods * self.per_period + self.integral(dt - periods * self.period)"
CASES=60
m=src/attitude.rs
try ForcePartials $m "if moving { line } else { sight }.cross(v)" "if moving { sight } else { line }.cross(v)"
CASES="60 0 NDM"
m=src/ccsds/ndm.rs
try Ccsds $m "text.strip_prefix('\\u{feff}').unwrap_or(text)" "text"
try Ccsds $m "if std::mem::take(&mut leaf) {" "if leaf {"
CASES="gravity 12"
m=src/propagation/gravity/hessian.rs
try Partials $m "g[1] * (yp * yp - xp * xp)" "g[1] * (xp * xp - yp * yp)"
CASES=
m=src/attitude/sequence.rs
try Attitude $m "if date > range[1] => law(laws[1], date)" "if date > range[1] => law(laws[0], date)"
m=src/frames/realizations.rs
m=src/lof.rs
try Lof $m "if m.iter().flatten().any(|c| c.value() == 0.0) {" "if false {"
m=src/covariance.rs
try Interpolation $m "momentum.x == 0.0 && momentum.y == 0.0" "momentum.x == 0.0 || momentum.y == 0.0"
m=src/attitude/free.rs
try Attitude $m "else if rate.x.abs() >= rate.y.abs() {" "else if rate.x.abs() >= 1.3 * rate.y.abs() {"
m=src/frames/equinox.rs
try Ground $m "Dual::constant(t / JULIAN_CENTURY)" "Dual::constant(t * inverse)"
try Ground $m "rate: teme.apply(tod.rate)" "rate: tod.rate"
try Ground $m "C.nutation(date, tc, true)" "C.nutation(date, tc, false)"
m=src/lof.rs
try Lof $m "let spin = if a == Vector3::ZERO {" "let spin = if a.x == 0.0 {"
try Lof $m "let at_pole = [p.x, p.y, v.x, v.y, a.x, a.y] == [0.0; 6];
            let moving" "let at_pole = p.x == 0.0 && p.y == 0.0;
            let moving"
try Lof $m "let at_pole = [p.x, p.y, v.x, v.y, a.x, a.y] == [0.0; 6];
            let moving" "let at_pole = p == v;
            let moving"
m=src/refraction.rs
try Magnetic $m "if x <= middle { tol } else { -tol }" "if x < middle { -tol } else { tol }"
try Magnetic $m "((v, fv), (w, fw)) = ((w, fw), (u, fu)); }" "((v, fv), (w, fw)) = ((u, fu), (u, fu)); }"
m=src/orbits/keplerian_partials.rs
try Elements $m "let ux = 1.0 / (m * m + mu * abs_a).sqrt();" "let ux = 1.0 / (m * m + mu * abs_a).sqrt() * 1.0000000000000002;"
try Elements $m "[1.0, -e / (1.0 + r / abs_a)]" "[1.0, -e / (r / abs_a + 1.0) * 1.0000000000000004]"
try Elements $m "[row, row.scale(epsilon * k) - de.scale(s * k / epsilon)]" "[row, row.scale(epsilon * k) - de.scale(s * (k / epsilon))]"
m=src/math/matrix.rs
try Attitude $m "/ (x[k] * v[k]);
        for i in k..y.len()" "/ x[k] / v[k];
        for i in k..y.len()"
m=src/frames/dual.rs
try Attitude $m "linear_combination([self.d, -self.v], [b.v, b.d]) * (inverse * inverse)" "linear_combination([self.d, -self.v], [b.v, b.d]) * inverse * inverse"
m=src/math/levenberg_marquardt.rs
try Conversion $m "norm == 0.0 { FIRST_STEP } else { FIRST_STEP * norm }" "norm == 0.0 { FIRST_STEP } else { 0.5 * FIRST_STEP * norm }"
try Conversion $m "radius = factor * min(radius, 10.0 * length);" "radius = factor * radius;"
try Conversion $m "parameter == 0.0 || ratio >= 0.75" "ratio >= 0.75"
try Conversion $m "if s > longest { (next, longest) = (i, s); }" "if s >= longest { (next, longest) = (i, s); }"
try Conversion $m "let alpha = if x > 0.0 { -longest.sqrt() } else { longest.sqrt() };" "let alpha = if x >= 0.0 { -longest.sqrt() } else { longest.sqrt() };"
try Conversion $m "if excess <= 0.1 * radius { return 0.0; }" "if excess <= 0.05 * radius { return 0.0; }"
try Conversion $m " max(low, parameter + correction)" "parameter + correction"
try Conversion $m "if x.abs() < diagonal[k].abs() {" "if x.abs() <= 0.5 * diagonal[k].abs() {"
m=src/math/lanes.rs
try Math $m "-g + 13.07" "-g + 13.17"
CASES="200 one,enabled"
m=src/events/live.rs
try Event $m "fast::min(-f64::MIN_POSITIVE, fast::min(-g, g))" "fast::min(-g, g)"
try Event $m "Negative if !up && g <= 0.0 => Opposite" "Negative if !up && g <= 0.0 => Same"
try Event $m "let up = before >= 0.0;" "let up = before > 0.0;"
try Event $m "(false, Opposite) => if up { Negative } else { Positive }" "(false, Opposite) => if up { Positive } else { Negative }"
try Event $m "(None, (history.current() == Shape::Same) == increasing)" "(None, increasing)"
CASES="200 later"
try Event $m "if up >= down { fast::max(a, b) }" "if up <= down { fast::max(a, b) }"
try Event $m "(Some(if increasing { -up } else { -down }), increasing)" "(Some(if increasing { -down } else { -up }), increasing)"
CASES="200 longitude"
try Event $m "g.abs() < 0.5 * PI)" "g.abs() < PI)"
CASES="200 position"
try Event $m "while delta.abs() >= 3.5 {" "while delta.abs() >= 3.4 {"
try Event $m "1f64.copysign((r0 - target) * sign)" "1f64.copysign(r0 - target)"
CASES="200 magnetic"
try Event $m "known.as_ref().is_none_or(|k| k.0 != year)" "known.is_none()"
try Event $m "if *below { point.altitude = 0.0; }" ""
CASES="300 icgem"
m=src/propagation/icgem.rs
try GravityFile $m "(m <= n && n <= degree" "(n <= degree"
try GravityFile $m "next.0 <= Some(date)" "next.0 < Some(date)"
try GravityFile $m "if self.list[self.last].0 != Some(date) {" "if true {"
try GravityFile $m "self.last = if self.list[first].0 == Some(from) { first } else { first + 1 };" "self.last = first;"
try GravityFile $m "let rest = (Some(to), self.list[end].1);" "let rest = (Some(to), None);"
try GravityFile $m "self.containers[c].clone()" "vec![None; size]"
try GravityFile $m "if start < Some(from) {" "if start <= Some(from) {"
try GravityFile $m "next.0 < Some(to))" "next.0 <= Some(to))"
try GravityFile $m "spans.after(self.copy(container, size), to);" ""
try GravityFile $m "else if container.is_none() {" "else if false {"
try GravityFile $m "if !spans.ends_by(at, to) { spans.before(self.copy(spans.list[at].1, size), to); }" ""
try GravityFile $m "active.push(spans.list[at].1);" "active.extend(spans.list[at].1);"
try GravityFile $m "file.varying = file.varying.finish();" ""
try GravityFile $m 'if spans { Some((date(extra[0], how)?, date(extra[1], how)?)) } else { None };
        // one date holds for a whole file without spans
        let reference = match span { Some(span) => Some(span.0), None if tab[0] == "gfct" => Some(date(extra[0], how)?), None => None };
        if !spans && let (Some(known), Some(date)) = (varying.parts.first().map(|p| p.reference), reference) && known != date { return how.fail(other_date(known, date)); }' ""
try GravityFile $m "(*place)?]" "(*place).unwrap_or(0)]"
try GravityFile $m "span.map_or(part.reference, |s| s.0)" "part.reference"
CASES="400 icgem"
try GravityFile $m "if degree < 0 { return how.fail(no_term(degree, 0, degree, degree)); }" "let degree = degree.max(0);"
CASES="400 grgs"
try GravityFile $m "{ c.is_ascii() && c.is_whitespace() }" "{ c.is_whitespace() }"
CASES=
try GravityFile $m "if !(0..=86400).contains(&time) { return how.break_off(Error::new(Orekit::OutOfRangeSecondsNumberDetail, [f64::from(time).into(), 0.into(), 86401.into()])); }" ""
try GravityFile $m '// these have dates, each for itself
        let (spans, wave) = (version >= 2.0, tab[0] == "asin" || tab[0] == "acos");
        if tab.len() < 5 + if tab[0] != "gfct" && !wave && !spans { 0 } else { sigmas + 1 + if spans { 1 + wave as usize } else { 0 } } || spans && tab[0] == "dot" { return None; }' ""
try GravityFile $m 'if spans { Some((date(extra[0], how)?, date(extra[1], how)?)) } else { None };
        // one date holds for a whole file without spans
        let reference = match span { Some(span) => Some(span.0), None if tab[0] == "gfct" => Some(date(extra[0], how)?), None => None };
        if !spans && let (Some(known), Some(date)) = (varying.parts.first().map(|p| p.reference), reference) && known != date { return how.fail(other_date(known, date)); }' ""
try GravityFile $m "if in_header || empty ||" "if in_header ||"
CASES="400 grgs"
m=src/propagation/icgem/formats.rs
try GravityFile $m "[\"SIGMA C\", \"SIGMA S\"].iter()" "[\"SIGMA C\"].iter()"
try GravityFile $m "[\"SIGMA C\", \"SIGMA S\"].iter()" "[\"SIGMA S\"].iter()"
try GravityFile $m "words().len() > 10" "words().len() > 11"
try GravityFile $m "if words.len() == 4 && !line.ends_with(blank) || !is_count(found) { return None; }" ""
try GravityFile $m "if words.len() == 4 && !line.ends_with(blank) || !is_count(found) { return None; }" "if words.len() == 4 { return None; }"
CASES="400 egm"
try GravityFile $m 'if n > wanted.degree || m > wanted.order { return Some(()); }' 'if n > wanted.degree || m >= wanted.order { return Some(()); }'
CASES="400 sha"
try GravityFile $m "if !is_count(n) || !is_count(m) || !" "if !"
try GravityFile $m "|| !is_count(order) {" "{"
CASES="400 grgs"
try GravityFile $m "!text.is_empty() && text.bytes().all(|c| c.is_ascii_digit())" "!text.is_empty()"
CASES=
m=src/math/eigen.rs
try ThreeBody $m "if iteration == 30 {" "if iteration == 31 {"
try ThreeBody $m "let root = if self.y < self.x { -s.sqrt() } else { s.sqrt() };" "let root = s.sqrt();"
try ThreeBody $m "(0.964, 0.964, 0.964)" "(0.964, 0.964, 0.946)"
m=src/geodetic.rs
try Attitude $m "k((a * e2 / g).copysign(-z.value()))" "k((a * e2 / g).copysign(z.value()))"
CASES="0 0 OCM"
m=src/ccsds/ocm.rs
try Ccsds $m "\"MGO\", \"NSO\", \"UFO\"" "\"MGO\", \"UFO\""
try Ccsds $m "!matches!(f.kind, Orbit | Spacecraft)" "!matches!(f.kind, Spacecraft)"
try Ccsds $m "\"BACKUP\", \"STANBY\"" "\"BACKUP\", \"STANDBY\""
CASES="0 0 OMM"
m=src/ccsds/odm.rs
try Ccsds $m "number(\"MEAN_MOTION\", \"rev/d\").open()" "number(\"MEAN_MOTION\", \"rev/d\")"
CASES=60
m=src/math/levenberg_marquardt.rs
try Conversion $m "0.5 * slope / (slope + 0.5 * actual)" "0.5 * slope / (slope - 0.5 * actual)"
CASES=
try Conversion $m "if first { radius = min(radius, length); }" ""
try Conversion $m "if 0.1 * next_cost < current_cost {" "if next_cost < current_cost {"
try Conversion $m "if longest <= RANK { rank = k; break; }" ""
CASES="200 field"
m=src/frames/dual.rs
try Event $m "[-q0, q1, q2, q3]" "[-q0, q1, q2, -q3]"
try Event $m "r0 * q0 - (r1 * q1 + r2 * q2 + r3 * q3)" "r0 * q0 - r1 * q1 - r2 * q2 - r3 * q3"
CASES=
m=src/frames/equinox.rs
try EarthFrames $m "Dual { v: t * inverse, d: inverse }" "Dual { v: t / JULIAN_CENTURY, d: inverse }"
m=src/frames/dual.rs
try Attitude $m "Self { v: scalb(self.v, n), d: scalb(self.d, n) }" "Self { v: scalb(self.v, n), d: self.d }"
m=src/collision.rs
CASES="300 beta"
m=src/events/measures.rs
try Event $m "limit - (FRAC_PI_2 - s.object(sun, *frame).angle(p.cross(v)))" "limit - (FRAC_PI_2 - s.object(sun, *frame).angle(p.cross(v))) + 1e-15"
try Event $m "limit - (FRAC_PI_2 - s.object(sun, *frame).angle(p.cross(v)))" "limit - (FRAC_PI_2 - s.object(sun, *frame).angle(p.cross(v))) + 1e-12"
CASES="500 not,and,or"
m=src/events/live.rs
try Event $m "Unset if g < 0.0 => if !increasing { if forward { Same } else { Negative } }" "Unset if g < 0.0 => if !increasing { if forward { Same } else { Positive } }"
CASES="400 0 ACM"
m=src/ccsds/acm.rs
try Ccsds $m "\"OBJECT_NAME\" => out.required(m, &[k.name])?," ""
CASES=
m=src/math/lanes.rs
try Math $m "ax.le(Self::splat(3294198.0)).all()" "ax.le(Self::splat(3.0e15)).all()"
try Math $m "let g = (-1.7168146928204136 * inv * inv + 8.0) * inv;" "let g = (-1.5168146928204136 * inv * inv + 8.0) * inv;"
try Math $m "|| y.trunc() == y { return" "{ return"
m=src/math/roots.rs
try GnssAttitude $m "relative: 1e-14, value: 1e-15" "relative: 1e-14, value: 1e-13"
CASES=4000
m=src/geodetic.rs
try DelayPartials $m "a > b + 27" "a > b + 20"
try DelayPartials $m "k(a * a / (a * g))" "k(a * 0.9999999999999999 / g)"
try DelayPartials $m "k(a * a * (g * g) / a)" "k(a * a / a)"
try DelayPartials $m "if r.value() <= THRESHOLD * z.value().abs() {" "if r.value() < 0.5 * THRESHOLD * z.value().abs() {"
CASES=20
m=src/attitude.rs
try Force $m "from_axes([c.0.map(|c| -c), b.0, sight.normalize().0])" "from_axes([c.0.map(|c| -c), b.0, sight.0])"
try Force $m "pointing(q.apply_inverse(earth.below(q.apply(p))), p, v)" "pointing(q.apply_inverse(earth.below(q.apply(p)).scale(1.0 + 1e-13)), p, v)"
CASES="400 position"
m=src/events/live.rs
try Event $m "if (delta - offset) * self.sign >= 0.0 { (-period, 0.0) } else { (0.0, period) }" "if (delta - offset) * self.sign >= 0.0 { (0.0, period) } else { (-period, 0.0) }"
CASES="600 one,enabled"
try Event $m "if self.changes.len() > PLACES {" "if self.changes.len() > 2 {"
CASES=100
m=src/math/levenberg_marquardt.rs
try Conversion $m "sum.abs() / (triangle.norms[pj] * current_cost)" "sum.abs() / triangle.norms[pj]"
CASES=
m=src/events/measures.rs
try Event src/refraction.rs "e > -2.0 && e < 89.89" "e > -1.0 && e < 89.89"
m=src/math/eigen.rs
try ThreeBody $m "const MOST_ITERATIONS: u32 = 100;" "const MOST_ITERATIONS: u32 = 4;"
CASES="250 drivers"
m=src/events/live.rs
try Event $m "dates.iter().find(|&&d| s.date < d)" "dates.iter().rev().find(|&&d| s.date < d)"
try Event $m "+ gap / 2.0" "+ 1.5 * gap"
CASES=200
try Force $m "dates.iter().find(|&&d| s.date < d)" "dates.iter().rev().find(|&&d| s.date < d)"
m=src/geodetic.rs
try Force $m "sp * (0.0 + n * (g * g))" "sp * (n * g * g)"
CASES=
try Event $m "sp * (0.0 + n * (g * g))" "sp * (n * g * g)"
try Event $m "let r = (n + 0.0) * cp;" "let r = n * cp * 1.0000000000000002;"
CASES=60
try Correction $m "    longitude.v = normalize_angle(longitude.v, 0.0);" "    longitude.v = normalize_angle(longitude.v, PI);"
try Measurement $m "sp * (altitude + n * (g * g))" "sp * (altitude + n * g * g)"
try Measurement $m "    longitude.v = normalize_angle(longitude.v, 0.0);" "    longitude.v = normalize_angle(longitude.v, PI);"
try Correction $m "k(a * a / (a * g))" "k(a / g * 1.000001)"
CASES="100 one,enabled"
m=src/events/live.rs
try Event $m "known = self.changes.iter().rev().find(" "known = self.changes.iter().find("
CASES="200 one,enabled"
try Event $m "Same if up && g <= 0.0 => Positive" "Same if up && g <= 0.0 => Negative"
try Event $m "Positive if up && g >= 0.0 => Opposite" "Positive if up && g >= 0.0 => Same"
try Event $m "Unset if g < 0.0 => if !increasing { if forward { Same } else { Negative } }" "Unset if g < 0.0 => if !increasing { if forward { Negative } else { Negative } }"
CASES=
try NumericalEvent $m "history.restart_towards(forward); *before = f64::NAN;" "history.restart_towards(forward);"
CASES=NRLMSISE
m=src/atmosphere/msis.rs
try Atmosphere $m "d *= (tn3[0] / (1.0 / s3.at(x))) * exp(-min(MIN_TEMP, gamma * s3.integral(x)));" "d *= (tn3[0] / (1.0 / s3.at(x))) * exp(-(gamma * s3.integral(x)));"
try Atmosphere $m "let x = self.zeta(alt, ZN3[0]) / span;" "let x = self.zeta(alt.max(0.0), ZN3[0]) / span;"
unset CASES
m=src/frames/accelerated.rs
try FrameTree $m "psi + psi_planets" "psi_planets + epsilon_planets"
try FrameTree $m "epsilon + epsilon_planets" "epsilon"
try FrameTree $m "(mean + (epsilon + dd_epsilon))" "((mean + epsilon) + dd_epsilon)"
try FrameTree $m "(r1 * q2 - r2 * q1)" "(r2 * q1 - r1 * q2)"
try FrameTree $m "about(3, chi)" "about(3, -chi)"
try FrameTree src/frames/poisson.rs "phase.compose([s, c, -s])" "phase.compose([s, c, s])"
try FrameTree src/frames/poisson.rs "&phase(m, &bend, planets).0" "&phase(m, &rate, planets).0"
try FrameTree src/frames/poisson.rs "sidereal::polynomial(s, tc) * sin + sidereal::polynomial(c, tc) * cos," "sin * s[0] + cos * c[0],"
try FrameTree src/frames/poisson.rs "None => sin * s + cos * c," "None => sin * s + cos * -c,"
try FrameTree src/frames/eop.rs "|h| h.value_at(Second::variable(0.0)))" "|h| h.value_at(Second { v: 0.0, d: 1.0, dd: 1e-18 }))"
try FrameTree src/frames/eop.rs "|h| h.value_at(Second::variable(0.0)))" "|h| h.value_at(Second::variable(0.0)).map(|s| Second { dd: 0.0, ..s }))"
m=src/frames/realizations.rs
try FrameTree $m "[1.0, dt, 0.5 * dt * dt]" "[1.0, dt, dt * dt * f64::NAN]"
try FrameTree $m ".then(&FullTransform { turn: Motion::uniform(rotation, self.rate), ..FullTransform::IDENTITY })" ".then(&FullTransform { turn: Motion::still(rotation), ..FullTransform::IDENTITY })"
m=src/frames/tree/steps.rs
try FrameTree $m "const MOVING: bool = false;" "const MOVING: bool = true;"
try FrameTree $m "PZ90_11.still(at.date)" "PZ90_11.still(at.date).inverse()"
try FrameTree $m "|h| h.still(at.date)" "|h| h.still(at.date).inverse()"
try FrameTree $m "|h| h.full(at.date)" "|h| h.still(at.date).into()"
try FrameTree $m "EarthFrame::Tod => turn(accelerated::nutation(&at.earth.eop, at.date))," ""
try FrameTree $m "if std::ptr::eq(instant.earth, earth) { return then(instant); }" "return then(instant);"
try FrameTree $m "if of_data == version { raw }" "if true { raw }"
try FrameTree $m "PLUS_K, angle, Convention::FrameTransform" "PLUS_K, angle, Convention::VectorOperator"
try FrameTree $m "provider.kinematic(tree, date)" "provider.full(tree, date).into()"
try FrameTree $m "Self { provider.fixed(tree, date) }" "Self { provider.full(tree, date).into() }"
m=src/frames/tree/known.rs
try FrameTree $m "let bare = Data::Bare(Conventions::Iers1996);" ""
try FrameTree $m "Tod | Ecliptic | Cirf | Veis1950)" "Tod | Ecliptic | Cirf)"
try FrameTree $m "Mod if corrected && conventions" "Mod if conventions"
try FrameTree $m "n.parent == Some(parent) && n.way.is(&way)" "n.way.is(&way)"
m=src/frames/tree.rs
try FrameTree $m "| Way::Teme)" ")"
try FrameTree $m "self.node(from).sidereal || self.node(to).sidereal" "self.node(to).sidereal"
try FrameTree $m "depth > above &&" ""
m=src/frames/tree/change.rs
try FrameTree $m "let within = |f| f == frame || self.is_below(f, frame);" "let within = |f| self.is_below(f, frame);"
try FrameTree $m "if change == FullTransform::IDENTITY { change } else { change.inverse() }" "change"
try FrameTree $m "if change == FullTransform::IDENTITY { change } else" ""
try FrameTree $m "parent_to_a.then(&a_to_b.then(&self.transform(b, frame, date)))" "parent_to_a.then(&a_to_b).then(&self.transform(b, frame, date))"
try FrameTree $m "turn: Motion::still(turn.rotation), ..FullTransform::IDENTITY" "turn, ..FullTransform::IDENTITY"
try FrameTree $m "name, self.is_inertial(reference))" "name, self.is_inertial(frame))"
try FrameTree $m "if let Some(frame) = self.waiting(parent).frame { self.settle(child, frame); }" ""
try FrameTree $m "for child in children { self.settle(child, frame); }" ""
try FrameTree $m "let name = self.waiting(parent).name.clone();" "let name = self.waiting(child).name.clone();"
try FrameTree $m "self.changes.len() > self.most" "self.changes.len() > self.most + 1"
try FrameTree $m "*asked = self.asked;
        self.order.insert(self.asked, date.clone());" "*asked = self.asked; self.order.insert(self.asked, self.order.first_key_value().map_or(date.clone(), |o| o.1.clone()));"
try FrameTree $m "let at = self.at::<FullTransform>(from, to, date);
            let change = self.compose(from, to, date, |frame| T::from(self.step_at(frame, &at))).0;" "let at = self.at::<T>(from, to, date);
            let change = self.compose(from, to, date, |frame| self.step_at(frame, &at)).0;"
try FrameTree $m "T::latest(&mut kept()).put(date, change);" ""
try FrameTree $m "date: Epoch) -> Option<T> {
        let peer = self.node(from).peer.as_ref().filter(|p| p.to == to)?;" "date: Epoch) -> Option<T> {
        let peer = self.node(from).peer.as_ref().filter(|_| from != to)?;"
m=src/frames/tree/moving.rs
try FrameTree $m "self.orbit.shifted(date.since(self.date)).and_then(|o| Ok(" "self.orbit.shifted(self.date.since(date)).and_then(|o| Ok("
try FrameTree $m "fn position(&self, date: Epoch) -> Vector3 { self.orbit.position_after(date.since(self.date)).unwrap_or(UNKNOWN) }" ""
try FrameTree $m "if v.x.is_nan()" "if false"
try FrameTree $m "-> Transform { tree.step(*self, date) }" "-> Transform { self.full(tree, date).into() }"
try FrameTree $m "-> StaticTransform { tree.step(*self, date) }" "-> StaticTransform { self.full(tree, date).into() }"
try FrameTree $m "Provider for Between<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform {" "Provider for Between<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform { if true { return self.raw.full(tree, date); }"
try FrameTree $m "Provider for Continued<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform {" "Provider for Continued<P> {
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform { if true { return self.raw.full(tree, date); }"
try FrameTree $m "FullTransform { turn, translation: -p, velocity: -v, acceleration: -a }" "FullTransform { turn, translation: -p, velocity: -v, acceleration: Vector3::ZERO }"
try FrameTree $m "translation: -self.mover.position(tree, self.parent, date)" "translation: -self.mover.state(tree, self.parent, date)[0]"
try FrameTree $m "if self.axes.inertial { still } else" ""
try FrameTree $m "tree.transform::<Transform>(self.parent, self.axes, date).spin.into()" "Transform::from(tree.transform::<FullTransform>(self.parent, self.axes, date)).spin.into()"
try FrameTree $m "rotation: tree.transform::<StaticTransform>(self.parent, self.axes, date).rotation" "rotation: tree.transform::<FullTransform>(self.parent, self.axes, date).turn.rotation"
try FrameTree $m "station.frame().into(), name, false)" "station.frame().into(), name, true)"
try FrameTree $m "frame.name(), true))" "frame.name(), false))"
try FrameTree $m "-p.scale(self.ratio)" "-p.scale(1.0 - self.ratio)"
try FrameTree $m "Hanging::shifted(raw, hourly())" "Hanging::by(raw)"
try FrameTree $m "Tracking::new(self.position(from, station, date, p))" "Tracking::new(self.position_velocity(from, station, date, p, p).0)"
try FrameTree $m "p.dot(v) / p.norm()" "p.normalize().dot(v)"
m=src/frames/tree/states.rs
try FrameTree $m "if from == to { p } else" ""
try FrameTree $m "if from == to { (p, v) } else" ""
try FrameTree $m "if from == to { state } else" ""
try FrameTree $m "[from, to].into_iter()" "[from].into_iter()"
try FrameTree $m "if orbit.forced { self.state" "if true { self.state"
try FrameTree $m "[p, v, Vector3::ZERO]" "[p, v, a]"
try FrameTree $m ".filter(|_| new.variables != orbit.variables)" ""
try FrameTree $m "(values[5], rates[5]) = new.angle(kind)?;" "values[5] = new.angle(kind)?.0;"
try FrameTree $m "if from == to { return attitude; }" ""
try FrameTree $m "Convention::VectorOperator)" "Convention::FrameTransform)"
try FrameTree $m "rate + rotation.apply(back.rate)" "rate + back.rate"
try FrameTree $m "acceleration + rotation.apply(back.acceleration)" "acceleration"
try FrameTree src/orbits/orbit.rs "self.extra_acceleration()?.scale(dt * dt / 2.0) + ahead" "ahead"
try FrameTree src/orbits/orbit.rs "let ahead = reached(&self.kepler_shifted(dt)?)?;" "let ahead = self.kepler_shifted(dt)?.with_kind_of(self)?.position;"
CASES=
m=src/math/vector.rs
try FieldTime $m "if ARRAYS || n > 4 { low += sum; }" "if n > 4 { low += sum; }"
try FieldTime $m "if ARRAYS || n > 4 { low += sum; }" "if ARRAYS { low += sum; }"
try FieldTime $m "if n == 1 { return a * b; }" "if n == 1 { return a; }"
try FieldTime $m "for i in 1..n { let (a, b) = pair(i); s += a * b; }" ""
m=src/math/gradient.rs
try FieldTime $m "if is_negative(self.value()) { -self }" "if self.value().is_sign_negative() { -self }"
try FieldTime $m "is_negative(self.v) == is_negative(sign)" "is_negative(self.v) != is_negative(sign)"
m=src/math/scalar.rs
try FieldTime $m "x.is_sign_negative() && !x.is_nan()" "x < 0.0"
try FieldTime $m "a.to_bits().abs_diff(b.to_bits()) <= 1" "a == b"
try FieldTime $m "a.to_bits().abs_diff(b.to_bits()) <= 1" "a.to_bits().abs_diff(b.to_bits()) <= 2"
try FieldTime $m "a.abs() + b.abs() <= f64::from_bits(1)" "false"
try FieldTime $m "if y.is_infinite() && !x.is_infinite() { x } else { f64::NAN }" "f64::NAN"
try FieldTime $m "if n.is_infinite() { 0.0 } else { x - y * n }" "x - y * n"
try FieldTime $m "if r == 0.0 { r.copysign(x) } else { r }" "r"
try FieldTime $m "if ex > ey + 27 { return Real::abs(self); }" "if ex > ey + 26 { return Real::abs(self); }"
try FieldTime $m "if ey > ex + 27 { return Real::abs(b); }" "if ey > ex + 27 { return b; }"
try FieldTime $m "if x.is_nan() || y.is_nan() { return Self::from(f64::NAN); }" ""
try FieldTime $m "let middle = (ex + ey) / 2;" "let middle = 0;"
try FieldTime $m "f64::from_bits(v.to_bits() ^ 1)" "v.next_up()"
try FieldTime $m "if n % 2 == 0 { f64::NAN } else { -fast::pow(-self, 1.0 / f64::from(n)) }" "f64::NAN"
try FieldTime $m "1.0 / (3.0 * c * c)" "1.0 / (c * c * 3.0)"
try FieldTime $m "1.0 / (f64::from(n) * fast::powi(r, i64::from(n) - 1))" "r / (f64::from(n) * self.v)"
try FieldTime $m "self.compose(v, v * fast::log(base))
    }
    fn remainder(self, b: Self) -> Self {
        let v = remainder(self.v, b.v);" "Self { v, d: self.d.map(|d| v * d * fast::log(base)) }
    }
    fn remainder(self, b: Self) -> Self {
        let v = remainder(self.v, b.v);"
try FieldTime $m "d: std::array::from_fn(|i| self.d[i] - k * b.d[i])" "d: self.d"
try FieldTime $m "self * (1.0 / b)" "Self { v: self.v / b, ..self * (1.0 / b) }"
try FieldTime $m "let inverse = b.v.inverse();
        Self { v: self.v * inverse, d:" "let inverse = b.v.inverse();
        Self { v: self.v / b.v, d:"
try FieldTime $m "(a.v, x.d), (a.d, x.v), (b.v, y.d), (b.d, y.v)]) }
    }
    fn square(self) -> Self { self.compose(self.v.square(), self.v * 2.0) }" "(a.d, x.v), (a.v, x.d), (b.d, y.v), (b.v, y.d)]) }
    }
    fn square(self) -> Self { self * self }"
try FieldTime $m "self.compose(s, (s + s).inverse())" "Self { v: s, d: self.d / (s + s) }"
try FieldTime $m "T::combine([x.v, -x.d], [self.d, self.v])" "(x.v * self.d - x.d * self.v)"
try FieldTime $m "self.compose(self.v.asin(), (-self.v.square() + 1.0).sqrt().inverse())" "self.compose(self.v.asin(), (-self.v.square() + 1.0).inverse().sqrt())"
try FieldTime $m "(self.v * fast::log(10.0)).inverse()" "self.v.inverse() / fast::log(10.0)"
try FieldTime $m "if T::VARIES { self.sinh_cosh().0 } else { self.compose(self.v.sinh(), self.v.cosh()) }" "self.sinh_cosh().0"
try FieldTime $m "if T::VARIES { c.square() * 3.0 } else { c * 3.0 * c }" "(c.square() * 3.0)"
try FieldTime $m "let v = if T::VARIES { T::from(base).power(self.v) } else { self.v.exponential(base) };
        self.compose" "let v = self.v.exponential(base);
        self.compose"
try FieldTime $m "Self { v, d: self.d - ((self.v - v) / b.v).rint() * b.d }" "Self { v, d: self.d - ((self.v - v) / b.v) * b.d }"
try FieldTime $m "T::combine3([a.dd, a.d + a.d, a.v], [b.v, b.d, b.dd])" "T::combine3([a.v, a.d + a.d, a.dd], [b.dd, b.d, b.v]) + T::ZERO"
try FieldTime $m "T::combine3([a.dd, a.d + a.d, a.v], [b.v, b.d, b.dd])" "T::combine([a.dd, a.v], [b.v, b.dd]) + (a.d + a.d) * b.d"
try FieldTime $m "if T::VARIES { return self * self; }" ""
try FieldTime $m "if T::VARIES { return self * self; }" "return self * self;"
try FieldTime $m "if x.v.is_zero()" "if x.value() == 0.0"
try FieldTime $m "self.compose([self.v.log10(), slope, -(slope * inverse)])" "self.compose([self.v.log10(), slope, -(inverse * inverse / fast::log(10.0))])"
try FieldTime $m "self.compose([t, slope, slope * -2.0 * t])" "self.compose([t, slope, slope * (-2.0 * t.value())])"
try FieldTime $m "-self.v * slope * inverse" "-self.v * (slope * inverse)"
try FieldTime $m "square * -4.5 * self.v" "square * (self.v * -4.5)"
try FieldTime $m "if T::VARIES { below.inverse() * less } else { T::from(less) / below }" "below.inverse() * less"
try FieldTime $m "least * (p * (p - 1.0))" "least * p * (p - 1.0)"
try FieldTime $m "slope * (self.d.square() * log + self.dd)" "(slope * self.d.square() * log + slope * self.dd)"
try FieldTime $m "Self { v, d: self.d - k * b.d, dd: self.dd - k * b.dd }" "Self { v, d: self.d - k * b.d, dd: self.dd }"
try FieldTime $m "1 => (a.d + a.d, b.d)" "1 => (a.d, b.d)"
try FieldTime $m "fn addendum(self) -> Self { Self { v: T::ZERO, ..self } }
    scalar_by_parts!(v d);" "fn addendum(self) -> Self { Self { v: self.v.addendum(), ..self } }
    scalar_by_parts!(v d);"
try FieldTime $m "fn addendum(self) -> Self { Self { v: T::ZERO, ..self } }
    scalar_by_parts!(v d dd);" "fn addendum(self) -> Self { Self { v: self.v.addendum(), ..self } }
    scalar_by_parts!(v d dd);"
m=src/time/field.rs
try FieldTime $m "self.date == other.date && self.shift" "self.shift"
try FieldTime $m "self.shift.addendum().same(other.shift.addendum())" "self.shift == other.shift"
try FieldTime $m "365.242198781" "365.2421987"
try FieldTime $m "2400000.5" "2400001.5"
try FieldTime $m "date: date.shifted(elapsed.value()), shift: elapsed.addendum()" "date: date.shifted(elapsed.value()), shift: elapsed"
try FieldTime $m "pivot.offset_from_tai(&date)) * -1.0)" "scale.offset_from_tai(&date)) * -1.0)"
try FieldTime $m "* -1.0)
" "* 1.0)
"
try FieldTime $m "(milliseconds.value() / (1000.0 * JULIAN_DAY)).floor() as i32" "(milliseconds.value() / (1000.0 * JULIAN_DAY)) as i32"
try FieldTime $m "milliseconds / 1000.0 - " "milliseconds * 1e-3 - "
try FieldTime $m "(year - 2000.0) * JULIAN_YEAR" "(year - 2000.0) * 365.25 * JULIAN_DAY"
try FieldTime $m "(JULIAN_DAY * -36525.0 + JULIAN_DAY * 0.31352)" "JULIAN_DAY * -36525.0 + JULIAN_DAY * 0.31352"
try FieldTime $m "epoch.filter(|_| preamble[0] & 0x70 == 0x20)" "epoch"
try FieldTime $m "Epoch((b.date.0 + a.date.0).div(2))" "Epoch(b.date.0.div(2) + a.date.0.div(2))"
try FieldTime $m "(b.shift + a.shift) * 0.5" "b.shift"
try FieldTime $m "Derivative1 { v: self.shift, d: T::ONE }" "Derivative1 { v: self.shift, d: T::ONE + self.shift }"
try FieldTime $m "FieldEpoch::from(self.date).shifted_by(shift)" "FieldEpoch { date: self.date, shift }"
try FieldTime $m "Self { date: self.date.shifted_exact(offset), shift: self.shift }" "Self::from(self.date.shifted_exact(offset))"
try FieldTime $m "shift: self.shift + seconds.addendum() }" "shift: self.shift - seconds.addendum() }"
try FieldTime $m "{ self.shift - other.shift + self.date.since(other.date) }" "{ self.shift + self.date.since(other.date) }"
try FieldTime $m "{ self.shift - other.shift + self.date.since(other.date) }" "{ (other.shift - self.shift) * -1.0 + self.date.since(other.date) }"
try FieldTime $m "{ self.shift + self.date.since(other) }" "{ T::from(self.date.since(other)) }"
try FieldTime $m "{ self.shift - other.shift + self.date.since_exact(other.date).rounded(unit) as f64 }" "{ self.shift + self.date.since_exact(other.date).rounded(unit) as f64 }"
try FieldTime $m "self.date.since_exact(other).rounded(unit) as f64" "self.date.since_exact(other).rounded(Unit::Seconds) as f64"
try FieldTime $m "self.shift - other.shift + self.date.apparently_since(other.date, scale).to_f64()" "self.shift - other.shift + self.date.since(other.date)"
try FieldTime $m "compare(other).is_lt()" "compare(other).is_le()"
try FieldTime $m "compare(other).is_gt()" "compare(other).is_ge()"
try FieldTime $m "compare(other).is_le()" "compare(other).is_lt()"
try FieldTime $m "compare(other).is_ge()" "compare(other).is_gt()"
try FieldTime $m ".abs() < tolerance" ".abs() <= tolerance"
try FieldTime $m "if a.is_before(b) { (a, b) } else { (b, a) }" "(a, b)"
try FieldTime $m "self.date == a.date || self.date == b.date || self.is_between(a, b)" "self.date == a.date || self.is_between(a, b)"
try FieldTime $m "self.shift.addendum().is_zero()" "self.shift == T::ZERO"
try FieldTime $m "{ self.shift / JULIAN_DAY + self.date.julian_date(scale) }" "{ self.shift + self.date.julian_date(scale) }"
try FieldTime $m "self.shift / JULIAN_DAY + (self.date.julian_date(scale) - JULIAN_TO_MODIFIED)" "(self.shift / JULIAN_DAY + self.date.julian_date(scale)) - JULIAN_TO_MODIFIED * 1.000000000000001"
try FieldTime $m "if !self.date.is_finite() { return self.since_epoch(Epoch::J2000) / JULIAN_DAY; }" "if !self.date.is_finite() { return self.since_epoch(Epoch::J2000); }"
try FieldTime $m "month: 12, day: 31 }" "month: 12, day: 30 }"
try FieldTime $m "a.0.is_nan().cmp(&b.0.is_nan()).then(a.cmp(&b))" "a.cmp(&b)"
try FieldTime $m "self.0 + scale.offset_from_tai(self) + (-other.0) + (-scale.offset_from_tai(other))" "self.0 + scale.offset_from_tai(other) + (-other.0) + (-scale.offset_from_tai(other))"
m=src/time/scales.rs
try FieldTime $m "if !date.0.is_finite() {" "if date.0.is_nan() {"
try FieldTime $m "0, 0, TimeOffset::NAN)" "0, 0, TimeOffset::ZERO)"
try FieldTime $m "Date::from_j2000_day(i32::MIN)" "Date::from_j2000_day(i32::MIN + 1)"
try FieldTime $m "Date::from_j2000_day(i32::MAX)" "Date::from_j2000_day(i32::MAX - 1)"
try FieldTime $m "attos: 999_000_000_000_000_000" "attos: 999_999_999_999_999_999"
m=src/time/field.rs
try FieldTime $m "(time.to_f64() / JULIAN_DAY).floor()" "(time.seconds as f64 / JULIAN_DAY).floor()"
try FieldTime $m "self.date.j2000_day().wrapping_add(days)" "self.date.j2000_day().wrapping_add(days.max(-1))"
try FieldTime $m "i64::from(self.minute) - i64::from(from_utc)" "i64::from(self.minute) + i64::from(from_utc)"
m=src/time/field_scales.rs
try FieldTime $m "6.969290134e-10 + 32.184" "(6.969290134e-10) + 32.18400000000001"
try FieldTime $m "date.since_epoch(ORIGIN) * 6.969290134e-10" "date.since_epoch(Epoch::J2000) * 6.969290134e-10"
try FieldTime $m "tdb(date) + date.since_epoch(ORIGIN) * 1.550519768e-8" "date.since_epoch(ORIGIN) * 1.550519768e-8 + T::from(32.184)"
try FieldTime $m "date.date) + 10800.0" "date.date) + 10800.000000000002"
try FieldTime $m "hour: 12, minute: 0," "hour: 12, minute: 1,"
try FieldTime $m "Scale::Gmst(utc, dut1) => Scale::Ut1(utc, dut1).to_epoch" "Scale::Gmst(utc, _) => Scale::Utc(utc).to_epoch"
try FieldTime $m "((t * -0.0000062 + 0.093104) * t + 8640184.812866) * t + 24110.54841" "(t * t * t * -0.0000062 + t * t * 0.093104) + t * 8640184.812866 + 24110.54841"
try FieldTime $m "gmst + self.ut1(history, dut1, date)" "gmst + self.ut1(history, dut1, date).value()"
try FieldTime $m "((offset.value() + 43200.0) / JULIAN_DAY).floor()" "(offset.value() / JULIAN_DAY).floor()"
try FieldTime $m "reference.offset_from_tai(date) + clock.offset(date).map_or(T::from(f64::NAN), |o| o.bias)" "reference.offset_from_tai(date) + clock.offset(date).map_or(T::from(f64::NAN), |o| T::from(o.bias.value()))"
try FieldTime $m "self.ut1_utc.map_or_else(|| T::from(plain(date.date)), |f| f(date))" "T::from(plain(date.date))"
try FieldTime $m "self.offset_from_tai(date) - other.offset_from_tai(date)" "self.offset_from_tai(date) + -T::from(other.offset_from_tai(date).value())"
try FieldTime $m "T::from(self.scale.leap(date.date).to_f64())" "date.shift + self.scale.leap(date.date).to_f64()"
try FieldTime $m "-T::from(offset.to_f64())" "T::from(-offset.to_f64())"
try FieldTime $m "days * fast::to_radians(0.9856003)" "date.since_epoch(Epoch::J2000) * (fast::to_radians(0.9856003) / JULIAN_DAY)"
try FieldTime $m "T::from(32.184) + s * (c * (2.0 * 0.000014) + 0.001658)" "s * (c * (2.0 * 0.000014) + 0.001658) + 32.184"
try FieldTime $m "s * (c * (2.0 * 0.000014) + 0.001658)" "s * 0.001658 + s * c * (2.0 * 0.000014)"
m=src/time/clock_scales.rs
try FieldTime $m "scale.offset_from_tai(epoch) + TimeOffset::from_f64(count)" "scale.offset_from_tai(epoch) - TimeOffset::from_f64(count)"
try FieldTime $m "(count - self.count) / (1.0 + self.drift)" "(count - self.count) * (1.0 - self.drift)"
try FieldTime $m "self.count + (1.0 + self.drift) * date.since(self.epoch)" "self.count + date.since(self.epoch) + self.drift * date.since(self.epoch)"
try FieldTime $m "self.offset + TimeOffset::from_f64(self.drift * date.since(self.epoch))" "TimeOffset::from_f64(self.offset.to_f64() + self.drift * date.since(self.epoch))"
try FieldTime $m "date.since_epoch(self.epoch) * self.drift + self.offset.to_f64()" "T::from(date.date.since(self.epoch)) * self.drift + self.offset.to_f64()"
try FieldTime $m "self.reading.utc_time(0)" "self.reading.second"
try FieldTime $m "(elapsed - self.count) / (1.0 + self.drift)" "elapsed - self.count"
try FieldTime $m "TimeOffset::from_f64(o.bias)" "TimeOffset::from_f64(o.bias + o.rate)"
m=src/time/unit.rs
try FieldTime $m "Self::Hours => Ok(3600)" "Self::Hours => Ok(3601)"
try FieldTime $m "if count < -limit" "if count <= -limit"
try FieldTime $m "count.div_euclid(parts), attos: count.rem_euclid(parts)" "count / parts, attos: count.rem_euclid(parts)"
try FieldTime $m "if self.is_nan() || self.seconds >= 0" "if self.seconds > 0"
try FieldTime $m "self.attos >= ATTOS / 2" "self.attos > ATTOS / 2"
try FieldTime $m "let sign = if self.seconds < 0 { -1_i64 } else { 1 };" "let sign = 1_i64;"
try FieldTime $m "(self.attos + ATTOS / parts / 2) / (ATTOS / parts)" "self.attos / (ATTOS / parts)"
m=src/time/scales.rs
try FieldTime $m "seconds: 10800, attos: 0" "seconds: 10800, attos: 1"
try FieldTime $m "if !self.ordered || date.0.is_nan() { return" "if !self.ordered { return"
try FieldTime $m "t.later(-GLONASS_MINUS_UTC).unwrap_or(*t), from_utc) - GLONASS_MINUS_UTC" "*t, from_utc) - GLONASS_MINUS_UTC"
try FieldTime $m "Scale::Utc(u) | Scale::Glonass(u) => (u.inside_leap" "Scale::Utc(u) => (u.inside_leap"
try FieldTime $m "utc.inside_leap(date).is_some()" "utc.active(date).is_some()"
try FieldTime $m "self.leaps().map_or(60, |utc| utc.minute_duration(date))" "60"
try FieldTime $m "self.leaps().and_then(|utc| utc.active(date))" "self.leaps().and_then(|utc| utc.inside_leap(date))"
m=src/frames/sidereal.rs
try FieldTime $m "c.iter().rev().fold(T::ZERO, |p, &a| p * t + a)" "c.iter().rev().fold(T::ZERO, |p, &a| t * p + T::from(a))"
try FieldTime $m "fold(T::ZERO, |p, (i, &a)| p * t + i as f64 * a) / JULIAN_CENTURY" "fold(T::ZERO, |p, (i, &a)| p * t + i as f64 * a / JULIAN_CENTURY)"
try FieldTime $m "dt.value() as i64 / 86400" "dt.value() as i64 / 3600"
try FieldTime $m "dt - whole + ut1_tai" "dt + ut1_tai - whole"
try FieldTime $m "(rest + whole) * ERA_1B + rest * ERA_1A" "(rest + whole) * ERA_1B + rest * ERA_1A * 1.0000001"
try FieldTime $m "date.since_epoch(Epoch::J2000_TAI) + ut1_tai }" "date.since_epoch(Epoch::J2000) + ut1_tai }"
try FieldTime $m "0.093104, -6.2e-6];" "0.093104, 6.2e-6];"
try FieldTime $m "(ut1 + JULIAN_DAY / 2.0).remainder_of(JULIAN_DAY)" "ut1.remainder_of(JULIAN_DAY) + JULIAN_DAY / 2.0"
try FieldTime $m "(((t * d + c) * t + b) * t + a + in_day) * PER_SECOND" "(((t * d + c) * t + b) * t + (in_day + a)) * PER_SECOND"
try FieldTime $m "polynomial_rate(self.gmst_minus_era(), centuries(date)) + ERA_RATE" "T::from(ERA_RATE)"
try FieldTime $m "t * (3.0 * d) + 2.0 * c" "t * 3.0 * d + 2.0 * c"
try FieldTime $m "/ JULIAN_CENTURY + 1.0) * PER_SECOND" "/ JULIAN_CENTURY) * PER_SECOND + PER_SECOND"
try FieldTime $m "+ T::from(PI) }" "+ PI }"
try FieldTime $m "if self == Self::Iers2003 { GMST_MINUS_ERA_2003 }" "if self == Self::Iers2010 { GMST_MINUS_ERA_2003 }"
m=src/frames/eop/field.rs
try FieldTime $m "dut - near[0].ut1_utc > 0.9" "dut - near[0].ut1_utc > 1.9"
try FieldTime $m "if e.date <= date.date { before_leap" "if e.date < date.date { before_leap"
try FieldTime $m "if before_leap { dut1 } else { dut1 + 1.0 }" "dut1"
try FieldTime $m "-date.since_epoch(e.date), &[[T::from(dut)]]" "T::from(-date.date.since(e.date)), &[[T::from(dut)]]"
try FieldTime $m "* -JULIAN_DAY)" "* JULIAN_DAY)"
try FieldTime $m "!date.0.is_nan() && self.covers(date)" "self.covers(date)"
try FieldTime $m "Some(v) if self.tides => v + tide(),
            Some(v) => v," "Some(v) => v,"
try FieldTime $m "None if self.tides => tide()," "None if self.tides => T::ZERO + tide(),"
try FieldTime $m "Some(h.value_at(date.shift))" "Some(h.value_at(date.shift).map(|v| T::from(v.value())))"
try FieldTime $m "sin * s + cos * c
" "cos * c + sin * s * 1.000000000000001
"
try FieldTime $m "(T::ZERO - rate * c) * sin + (rate * s + 0.0) * cos" "(T::ZERO - rate * c) * sin + (rate * cos) * s"
try FieldTime $m "arguments_at(date, 32.184)" "arguments_at(date, 0.0)"
try FieldTime $m "(1..6).fold(x[0] * m[0]" "(0..5).fold(x[5] * m[5]"
m=src/math/hermite.rs
try FieldTime $m "v[k] = v[k] + c * top[k];" "v[k] = v[k] + T::from(top[k] * c.value());"
try FieldTime $m "let inverse = factorial.inverse();
                y = y.map(|y| y * inverse);" "y = y.map(|y| y / factorial);"
try FieldTime $m "factorial = factorial * i as f64;" "factorial = factorial + i as f64;"
try FieldTime $m "if x.same(x0) { return false; }" ""
try FieldTime $m "let inverse = (x - x0).inverse();" "let inverse = T::ONE / (x - x0);"
try FieldTime $m "*y = inverse * (*y - *low);" "*y = (*y - *low) * inverse;"
try FieldTime $m "*y = inverse * (*y - *low);" "*y = inverse * *y - inverse * *low;"
try FieldTime $m "            c = c * (x - x0);
        }
        v
    }

    /// The values and the first" "            c = c * (T::from(x.value()) - x0);
        }
        v
    }

    /// The values and the first"
try FieldTime $m "if j > 0 { c[j] = c[j] + T::from(j as f64) * c[j - 1]; }" "if j > 0 { c[j] = c[j] + c[j - 1]; }"
m=src/time/interpolation.rs
try FieldTime $m "points: 2, threshold: 1e-3" "points: 2, threshold: 1e-2"
try FieldTime $m "if self.points != 0 && samples.len() == self.points { Ok(samples) } else { self.around(samples, at, date) }" "self.around(samples, at, date)"
try FieldTime $m "n.saturating_sub(2).saturating_sub((self.points - 1) / 2)" "n.saturating_sub(1).saturating_sub((self.points - 1) / 2)"
try FieldTime $m ".abs() <= self.threshold" ".abs() < self.threshold"
try FieldTime $m "if at < first && near(first) { first }" "if at < first { first }"
try FieldTime $m "at > last && near(last) { last }" "at > last { last }"
try FieldTime $m "at.since(previous) / next.since(previous)" "at.since(previous) * next.since(previous).inverse()"
try FieldTime $m "s.at.since(at), &[[s.value]]" "T::from(s.at.date.since(at.date)), &[[s.value]]"
try FieldTime $m "tolerance.unwrap_or(1e-9)" "tolerance.unwrap_or(1e-3)"
m=src/clocks.rs
try FieldTime $m "terms.len() > 3" "terms.len() > 4"
try FieldTime $m "bias: self.bias + b.bias, rate: self.rate + b.rate" "bias: self.bias + b.bias, rate: self.rate - b.rate"
try FieldTime $m "acceleration: self.acceleration - b.acceleration" "acceleration: self.acceleration"
try FieldTime $m "bias: -self.bias, rate: -self.rate, acceleration: -self.acceleration" "bias: T::ZERO - self.bias, rate: -self.rate, acceleration: -self.acceleration"
try FieldTime $m "Gradient::variable(i, v)" "Gradient::variable(i, v) * 2.0"
try FieldTime $m "(*start, clock.as_ref().map(|c| c.vary(indices)))" "(*start, clock.as_ref().map(|c| c.map(&Gradient::constant)))"
unset CASES
c=src/gnss/custom.rs
try GnssFiles $c "Some(other) => *other == t, None => { self.types.push(t); true }" "Some(_) => true, None => { self.types.push(t); true }"
try GnssFiles $c "self.own_type(kind).map(|t| t.measured)" "kind.measured()"
try GnssFiles $c "self.own_type(kind).map_or(0, |t| t.code)" "kind.code()"
try GnssFiles $c "self.own_type(kind)?.signals.iter().find(|s| s.system == system)" "self.own_type(kind)?.signals.iter().find(|s| s.system >= system)"
m=src/gnss/observation.rs
try GnssFiles $m "Some(own) if h.system != MIXED => Some((own.scales)(h.system)?.1.file(self.utc))," "Some(own) => Some((own.scales)(h.system)?.1.file(self.utc)),"
try GnssFiles $m "(own.types)(&name).map(|t| t.name)" "ObsType::parse(&name)"
try GnssFiles $m "own.names.push((*system, found.iter().map(|t| t.name).collect()));" "own.names.push((*system, types.clone()));"
m=src/gnss/clock.rs
try GnssFiles $m "self.file.header.time_system = \"GPS\".into();" ""
try GnssFiles $m "(own.types)(name).map(|t| t.name)" "ObsType::parse(name)"
try RinexWriter src/gnss/clock_writer.rs "if let Some(scale) = h.own_scale { scale.file(utc) } else if" "if"
CASES= try RinexWriter src/gnss/clock_writer.rs "[LAST_YEAR.into(), 4.into()]" "[LAST_YEAR.into(), 5.into()]"
try RinexWriter src/gnss/observation_writer.rs "None => scales(b'G').ok_or_else(|| Error::unchecked(\"no time scale for GPS\"))? };" "None => (\"   \".to_string(), scales(b'G').ok_or_else(|| Error::unchecked(\"no time scale for GPS\"))?.1) };"
try RinexWriter $c "b'C' => Self::Offset(TimeOffset { seconds: -33, attos: 0 })," "b'C' => Self::Offset(TimeOffset { seconds: -19, attos: 0 }),"
CASES="20 combinations"
m=src/gnss/combination.rs
try GnssFiles $m ".unwrap_or((NO_SIGNAL, f64::NAN));" "?;"
try GnssFiles $m "(phase || kind != Combination::GeometryFree)" "true"
try GnssFiles $m "if a.signal == b.signal && a.signal != NO_SIGNAL { f(phase" "if a.signal == b.signal { f(phase"
try GnssFiles src/gnss/header.rs "if system == b'B' { return None; }" ""
unset CASES
try GnssProcessing src/gnss/smoothing.rs "file.measured(o.kind) != Some(Measured::Range)" "o.kind.measured() != Some(Measured::Range)"
unset CASES
# files that end within a message
m=src/gnss/rinex.rs
try RinexWriter $m "const START: [f64; 6] = [2.6e7, 1.0e-8, 0.9773843811168246, 0.0, 0.0, 0.0];" "const START: [f64; 6] = [2.6e7, 1.0e-8, 0.9773843811168245, 0.0, 0.0, 0.0];"
try RinexWriter $m "b.elements = limited_elements(b.elements)?;" ""
try RinexWriter $m "if n < 6 && !civil { b.accuracy = 0.0; }" "if n < 6 { b.accuracy = 0.0; }"
try RinexWriter $m "if n < 6 && !civil { b.accuracy = 0.0; }" "if n < 7 && !civil { b.accuracy = 0.0; }"
try RinexWriter $m "if n < 5 && civil && b.system == System::Beidou { d.orbit = 1; }" ""
try RinexWriter $m "if n < 5 && civil && b.system == System::Beidou { d.orbit = 1; }" "if n < 6 && civil && b.system == System::Beidou { d.orbit = 1; }"
try RinexWriter $m "notice.values.resize(all, 0.0);" "notice.values.resize(all.max(1) - 1, 0.0);"
try RinexWriter $m "date: GnssDate::NONE.date, values: Vec::new() });" "date: Epoch(crate::time::TimeOffset::ZERO), values: Vec::new() });"
try RinexWriter $m "State::First(Kind::Notice) => (Record::Notice, 0)," "State::First(Kind::Notice) => return Err(String::new()),"
CASES=1
try Gnss $m "Record::Glonass(nothing(-0.0)" "Record::Glonass(nothing(0.0)"
unset CASES
m=src/gnss/navigation_writer.rs
try RinexWriter $m "if b.sent.week == GnssDate::NONE.week {" "if false {"
try RinexWriter $m "if b.sent.week == GnssDate::NONE.week {" "if b.sent.seconds.is_nan() {"
try RinexWriter src/gnss/date.rs "week: i64::MIN," "week: 0,"
try RinexWriter $m ".any(|d| d.0.is_nan())" ".any(|_| false)"
unset CASES
m=src/gnss/frames.rs
try GnssMessage $m "(high as usize & 0x03) << 8" "(high as usize) << 8"
try GnssMessage $m "(high as usize & 0x03) << 8" "(high as usize & 0x01) << 8"
try GnssMessage $m "if checksum(frame) == 0 { self.used" "{ self.used"
try GnssMessage $m "            self.used += 1;" "            self.used += rest.len().min(3);"
try GnssMessage $m "if *rest.first()? == PREAMBLE {" "if *rest.first()? | 1 == PREAMBLE {"
try GnssMessage $m "let frame = rest.get(..end + TAIL)?;" "let Some(frame) = rest.get(..end + TAIL) else { self.used += 1; continue };"
try GnssMessage $m "Some(&frame[HEAD..end])" "Some(&frame[HEAD..end + (end == HEAD) as usize])"
try GnssMessage src/ffi/gnss_messages.rs "frames.used() - 3 - message.len()" "frames.used() - 2 - message.len()"
unset CASES
g=src/attitude/guidance.rs
try Guidance $g "filter(|_| !forward && self.past != self.future)" "filter(|_| !forward)"
try Guidance $g "filter(|_| !forward && self.past != self.future)" "filter(|_| false)"
try Guidance $g "if c.turning.is_none() { d.response = Response::Restart; }" ""
try Guidance $g "(&laws[..], changes.is_empty())" "(&laws[..], false)"
try Guidance $g "p.0.is_none_or(|d| d <= date)" "p.0.is_none_or(|d| d < date)"
try Guidance $g "self.0[i - 1].1 = phase; return;" "self.0[i].1 = phase; return;"
try Guidance $g "date < t.range[0]" "date <= t.range[0]"
try Guidance $g "&mut self.here(world, turn.date, from, Some(turn.earth))" "&mut self.here(world, turn.date, From::Course(course, turn.date), Some(turn.earth))"
try Guidance $g "let earth = (world.earth)(other);" "let earth = (world.earth)(date);"
try Guidance $g "(other.date(turn.date), there)" "(turn.date, there)"
try Guidance $g "(self.plan.laws[now].date(date), attitude)" "(date, attitude)"
try Guidance $g "if self.forward { [turn.anchor, there] } else { [there, turn.anchor] }" "[turn.anchor, there]"
try Guidance $g "Phase::Law(k) => self.plan.laws[*k].rotation(date, &mut self.here(world, date, From::Course(course, date), None))," "Phase::Law(_) => Some(self.motion(date, course, world)?.rotation),"
try Guidance $g "self.plan.changes.get(k).is_none_or(|c| c.turning.is_none()) && self.watching.frozen(k)" "self.watching.frozen(k)"
try Guidance $g "attitude.shifted(-d).rotation" "attitude.rotation"
try Guidance $g "self.watching.alone = Some(alone);" ""
try Guidance $g "course.passing(-d)" "course.passing(0.0)"
try Guidance $g " || !self.line.is_law(date, now)" ""
try Guidance $g "filter(|_| now != next)" "filter(|_| true)"
try Guidance $g "&mut self.here(world, other, from, Some(earth)))?;" "&mut self.here(world, other, from, Some(earth))).unwrap_or(Motion::still(Rotation::IDENTITY));"
try Guidance $g "let window = range[1].since(range[0]);
        if window < change.detector.threshold { return Err(Error::new(Orekit::TooShortTransitionTimeForAttitudesSwitch, [window.into(), change.detector.threshold.into()])); }" ""
try Guidance $g "turning.path.is_some().then_some(there)" "Some(there)"
try Guidance $g "turning.path.is_some().then_some(there)" "None"
try Guidance $g "self.add(Phase::Law(next), other);" ""
l=src/attitude/law.rs
try Guidance $l "if axes.is_defined(s.position, s.velocity) { Ok(s) }" "if true { Ok(s) }"
try Guidance $l "rate: offset.apply(self.rate)," "rate: offset.apply(self.rate) + Vector3::ZERO,"
try Guidance $l "Self::Turning(start, _) => start.shifted(date.since(*start))," ""
try Guidance $l "Self::Joined(laws) => joined(laws, date).map_or(date, |l| l.date(date))," ""
try Guidance $l "Self::Towards(target, _) =>" "Self::Towards(target, Yaw::Free) =>"
try Guidance $l "base.rotation(date, around)?" "base.motion(date, around)?.rotation"
try Guidance $l "Some(Rotation::aligning(seen, *axes)).filter(|q| !q.q0.is_nan() || span(seen)).ok_or_else(no_axes)?" "{ let _ = seen; self.motion(date, around).ok_or_else(no_axes)?.rotation }"
try Guidance $l "l.0 <= date" "l.0 < date"
try Guidance $l "return joined(laws, date).ok_or(Orekit::NotEnoughAttitudeProviders)?.rotation(date, around)" "return joined(laws, date).ok_or(Orekit::NotEnoughAttitudeProviders)?.motion(date, around).map(|m| m.rotation)"
try Guidance $l "let Some(axes) = axes else { return Ok(offset) };" "let Some(axes) = axes.as_ref().filter(|_| false) else { return Ok(offset) };"
m=src/propagation/ode.rs
try Guidance $m "Place::Start => step.k[0]" "Place::Start => [f64::NAN; N]"
try Guidance $m "Place::End => step.k[12]" "Place::End => step.k[0]"
try Guidance $m "Place::Inside => step.rates(at.0)" "Place::Inside => step.k[0]"
m=src/propagation/mod.rs
try Guidance $m "if frozen { guide.rotation(date, orbit, world) }" "if true { guide.rotation(date, orbit, world) }"
try Guidance $m "attitude.map(|a| a.shifted(dt).rotation)" "None"
try Guidance $m "self.watchers[i].as_ref().is_none_or(|w| w.frozen(k))" "true"
try Guidance src/propagation/ode.rs "{ self.y1[i] = f64::NAN; }" "{}"
try Guidance src/propagation/maneuvers.rs "if burn.thrust == 0.0 && !none { Vector3::ZERO }" "if false { Vector3::ZERO }"
try FreeManeuver src/propagation/maneuvers.rs "if burn.thrust == 0.0 && !none {" "if burn.thrust == 0.0 {"
try FreeForce src/forces/mod.rs "is_some_and(|law| law.has_no_axes(q))" "is_some_and(|_| false)"
# without this a propagation does not end
JAVA_LIMIT=150 try Guidance $m "(self.guide.is_some() || self.work.inside)" "self.work.inside"
try Guidance $m "if self.guide.is_some() || self.left_range { return None; }" "if self.left_range { return None; }"
try Guidance $m " || self.guide.is_some() }" " }"
try Guidance $m "self.met = met;" ""
try Guidance $m "Some(slope).filter(|s| !s[0].is_nan())" "None"
try Guidance $m "self.work.turned = self.guided(y, None," "let slope = self.slope;
            self.work.turned = self.guided(y, Some(&slope),"
try Guidance src/propagation/maneuvers.rs "(None, _) => work.turned.unwrap_or(Rotation::IDENTITY)" "(None, _) => Rotation::IDENTITY"
try Guidance src/propagation/events.rs "for i in 0..states.len() { if states[i].search(i, &from," "for i in (0..states.len()).rev() { if states[i].search(i, &from,"
unset CASES
m=src/estimation/several.rs
try SeveralEstimation $m "names.iter().filter(|n| *n < name)" "names.iter().take_while(|n| *n != name)"
try SeveralEstimation $m "Place { value: orbits + names.iter().take_while(|n| *n != name)" "Place { value: orbits + names.iter().filter(|n| *n < name)"
try SeveralEstimation $m "if !all.contains(&k) { all.push(k); }" "if !all.contains(&k) { all.insert(0, k); }"
try SeveralEstimation $m "Self::Together(_, outlier) => *outlier" "Self::Together(all, _) => all[0].outlier"
try SeveralEstimation $m "if own > 0 { each(k)? } else { Vec::new() }" "each(k)"
try SeveralEstimation $m "map(|p| p.column)" "map(|p| p.value)"
try SeveralEstimation $m "for (k, s) in self.sought.iter().enumerate() {
            let own" "for (k, s) in self.sought.iter().enumerate().rev() {
            let own"
try SeveralEstimation $m ".rev().find_map(" ".find_map("
try SeveralEstimation $m "{ second.steps = steps; }" "{ let _ = second; }"
try SeveralEstimation $m "of[of[i]]" "of[i]"
try SeveralEstimation $m "e.1.as_ref().filter(|_| o.of[1] == k)" "None"
try SeveralEstimation $m "for s in sought { for (&p, name)" "for s in sought.iter().rev() { for (&p, name)"
m=src/estimation/batch.rs
try SeveralEstimation $m "e.columns[i][last] += weight" "e.columns[i][last] = weight"
try SeveralEstimation $m "unknowns, sought[0].start," "unknowns, sought[sought.len() - 1].start,"
try SeveralEstimation $m "self.used = e.more.rows.iter().filter(|r| !e.more.left_out[r.0]).count();" "self.used = e.more.rows.len();"
m=src/estimation/filter.rs
try SeveralEstimation $m ".filter(|p| p.0 < width)" ""
try SeveralEstimation $m "{ row[p.column] = e" "{ row[p.column] += e"
try SeveralEstimation $m "iter().zip(&pictures[k].columns) {" "iter().zip(&pictures[k].columns).filter(|_| e.is_some()) {"
try SeveralEstimation $m "if self.in_blocks { dot_in_pieces } else { dot }" "dot"
try SeveralEstimation $m "&transposed(covariance), dot_in_pieces" "&transposed(covariance), dot"
try SeveralEstimation $m "&transposed(sight), dot_in_pieces" "&transposed(sight), dot"
try SeveralEstimation $m "noise.after(date.since(self.dates[k])" "noise.after(date.since(self.dates[0])"
try SeveralEstimation $m "after(&o.noise, self.dates.len() - 1)" "after(&o.noise, 0)"
try SeveralEstimation src/estimation/noise.rs "let d = deviations[i].value(dt); d * d } else" "let d = deviations[i].value(dt); d } else"
try SeveralEstimation src/estimation/unscented.rs "&transposed(difference), dot_in_pieces" "&transposed(difference), crate::math::matrix::dot"
try SeveralEstimation src/estimation/smoother.rs "if in_blocks { dot_in_blocks } else { dot_in_pieces }" "dot_in_blocks"
m=src/estimation.rs
try SeveralEstimation $m "if let Link::Range { .. } = kind { e.steps[0]" "{ e.steps[0]"
try SeveralEstimation $m "local.parameters[0].copy_from_slice(&value.d[12..]);" "local.parameters[0][..6].copy_from_slice(&value.d[12..18]);"
try SeveralEstimation $m "else { kind }, clock.changed(3, now))" "else { kind }, clock)"
unset CASES
# coordinates and orbits with derivatives, their interpolation, places in frames, values that change at dates
m=src/coordinates.rs
try FieldOrbit $m "velocity: self.velocity - b.velocity" "velocity: self.velocity + b.velocity"
try FieldOrbit $m "FieldPlace<T> { type Output = Self; fn neg(self) -> Self { self.map(|v| -v) } }" "FieldPlace<T> { type Output = Self; fn neg(self) -> Self { self.map(|v| Triple::ZERO - v) } }"
try FieldOrbit $m "self.map(|v| v.by(a))" "self.map(|v| v.scale(a))"
try FieldOrbit $m "Triple([a * v.x, a * v.y, a * v.z])" "Triple([a * v.x + 0.0, a * v.y, a * v.z])"
try FieldOrbit $m "let ratio = size / r;" "let ratio = size * r.inverse();"
try FieldOrbit $m "[pv * -3.0, -ratio], [a, v]" "[pv * -3.0, ratio], [a, v]"
try FieldOrbit $m "(v.norm_sq() + pa) * -3.0 / r2" "(v.norm_sq() + pa) * (r2.inverse() * -3.0)"
try FieldOrbit $m "ratio * 4.0 * pv" "ratio * pv * 4.0"
try FieldOrbit $m "aj / (size * r)" "aj / size / r"
try FieldOrbit $m "[scale, -scale], [end, start]" "[scale, -scale], [start, end]"
try FieldOrbit $m "[1.0, dt, 0.5 * dt * dt]" "[1.0, dt, dt * dt]"
try FieldOrbit $m "[T::ONE, dt, dt.square() * 0.5]" "[T::ONE, dt, dt * (dt * 0.5)]"
try FieldOrbit $m "[T::ONE, uv * -1.0]" "[T::ONE, -uv * 0.0 - uv]"
try FieldOrbit $m "uv * uv * 3.0 - v2 - uw" "uv * uv * 3.0 - (v2 + uw)"
try FieldOrbit $m "[1.0, 2.0, 1.0]" "[1.0, 1.0, 1.0]"
try FieldOrbit $m "self.place.shifted_by(dt).at(self.at.shifted_by(dt))" "self.place.shifted_by(dt).at(self.at.shifted_by(T::from(dt.value())))"
try FieldOrbit $m "self.place.shifted_by(T::from(dt.to_f64())).at(self.at.shifted_exact(dt))" "self.place.shifted_by(T::from(dt.to_f64())).at(self.at.shifted(dt.to_f64()))"
m=src/coordinates/turn.rs
try FieldOrbit $m "sum([-q2, -q3, q0, q1])" "sum([-q2, q3, q0, q1])"
try FieldOrbit $m "T::combine3(a, [x, y, z]) * 0.5" "T::combine3(a, [x, y, z]) / 2.0 + 0.0"
try FieldOrbit $m "[dx, dz, dy, x, z, y], 0.5" "[dx, dz, dy, x, y, z], 0.5"
try FieldOrbit $m "[q0, q1, -q2, d0, d1, -d2]" "[q0, q1, -q2, d0, d1, d2]"
try FieldOrbit $m "rate: spin(now, q.map(|q| q.d)), acceleration: spin(now, q.map(|q| q.dd))" "rate: spin(now, q.map(|q| q.d)), acceleration: spin(now, q.map(|q| q.d))"
try FieldOrbit $m "rotation.apply(from[i].velocity) - to[i].velocity" "to[i].velocity - rotation.apply(from[i].velocity)"
try FieldOrbit $m "[turned, rate.cross(to[i].velocity), rate.cross(rate.cross(ends[i])), to[i].acceleration]" "[turned, rate.cross(to[i].velocity), rate.cross(rate).cross(ends[i]), to[i].acceleration]"
try FieldOrbit $m "evolution.angle() / dt" "evolution.angle() * dt.inverse()"
try FieldOrbit $m "self.rotation.apply_inverse(-self.acceleration)" "-self.rotation.apply_inverse(self.acceleration)"
try FieldOrbit $m "self.acceleration, acceleration, self.rate.cross(rate)" "self.acceleration, acceleration, rate.cross(self.rate)"
try FieldOrbit $m "size * (dt.square() * 0.5)" "size * dt * (dt * 0.5)"
try FieldOrbit $m "size * dt.square() * 0.5" "size * dt * (dt * 0.5)"
try FieldOrbit $m "unwrap_or(FieldRotation::IDENTITY).compose(self.rotation, VectorOperator)" "map_or(self.rotation, |turn| turn.compose(self.rotation, VectorOperator))"
try FieldOrbit $m "self.rate.cross(velocity), self.rate.cross(cross)" "self.rate.cross(cross), self.rate.cross(velocity)"
try FieldOrbit $m "inverse * d[0] * -2.0" "inverse * (d[0] * -2.0) * 1.0000000000000002"
try FieldOrbit $m "-(k2 * T::combine3(r, d))" "k2 * -T::combine3(r, d) + 0.0"
try FieldOrbit $m "(d1.square() + d2.square() + d3.square())" "(d1.square() + d2.square()) - d3.square()"
try FieldOrbit $m "if sizes[0] >= sizes[1] { sizes[0] * tolerance } else { sizes[1] * tolerance }" "sizes[0] * tolerance"
try FieldOrbit $m "if left[0] <= threshold && left[1] <= threshold { return Ok(Triple::ZERO); }" "if left[0] <= threshold && left[1] <= threshold { return Err(too_large(left[0])); }"
try FieldOrbit $m "if left[0] <= threshold && left[1] <= threshold { return Ok(Triple::ZERO); }
        if let Some(i) = (0..2).find(|&i| sizes[i] <= threshold && left[i] >= threshold) { return Err(too_large(left[i])); }" ""
try FieldOrbit $m "v[0].cross(c[0]).by(square.inverse())" "v[0].cross(c[0]).by(square)"
try FieldOrbit $m "distance(c[i]).value();
        // Orekit does not say how large (finding NEW-1)
        if off > threshold" "distance(c[i]).value();
        // Orekit does not say how large (finding NEW-1)
        if off > threshold * 0.5"
try FieldOrbit $m "if v[k].value() > 0.0 { -norm }" "if v[k].value() >= 0.0 { -norm }"
try FieldOrbit $m "if a.value() == 0.0 { return None; }" ""
try FieldOrbit $m "(k..M).fold(T::ZERO, |sum, i| sum - column[i] * v[i])" "(k..M).rev().fold(T::ZERO, |sum, i| sum - column[i] * v[i])"
try FieldOrbit $m "self.turn.shifted_by(dt).at(self.at.shifted_by(dt).date.into())" "self.turn.shifted_by(dt).at(self.at.shifted_by(dt))"
try FieldOrbit $m "self.turn.revert().at(self.at.date.into())" "self.turn.revert().at(self.at)"
m=src/math/field_rotation.rs
try FieldOrbit $m "[q.q0, q.q1, q.q2, q.q3].map(|q| T::ZERO + q)" "[q.q0, q.q1, q.q2, q.q3].map(T::from)"
try FieldOrbit $m "Self(q.map(|q| inverse * q))" "Self(q.map(|q| q * inverse))"
try FieldOrbit $m "if convention == Convention::VectorOperator { -0.5 } else { 0.5 }" "if convention == Convention::VectorOperator { 0.5 } else { -0.5 }"
try FieldOrbit $m "if norm.value() == 0.0 { return Err(Hipparchus::ZeroNormForRotationAxis); }" ""
try FieldOrbit $m "Ok([a.unit()?, c.cross(a).unit()?, c].map(|v| v.0))" "Ok([a.unit()?, c.cross(a.unit()?), c].map(|v| v.0))"
try FieldOrbit $m "a[j] * x[i] + b[j] * y[i] + c[j] * z[i]" "a[j] * x[i] + (b[j] * y[i] + c[j] * z[i])"
try FieldOrbit $m "dot.value() < (2.0e-15 - 1.0) * n.value()" "dot.value() <= -n.value() * 1.1"
try FieldOrbit $m "let k = (q0 * n * 2.0).inverse();" "let k = (n * 2.0 * q0).inverse();"
try FieldOrbit $m "let q = (s + 1.0).sqrt() * 0.5; (q, q.inverse() * 0.25)" "let q = (s + 1.0).sqrt() * 0.5; (q, T::from(0.25) / q)"
try FieldOrbit $m "let s = m[0][0] - m[1][1] - m[2][2];
        if s.value() > -0.19" "let s = m[0][0] - m[1][1] - m[2][2];
        if s.value() > 0.19"
try FieldOrbit $m "Self([k * d1(), k * s2(), q, k * s0()])" "Self([k * d1(), k * s2(), q, k * s1()])"
try FieldOrbit $m "Self([-(r0 * q0 + r1 * q1 + r2 * q2 + r3 * q3)" "Self([r0 * q0 + r1 * q1 + r2 * q2 + r3 * q3"
try FieldOrbit $m "q0.value() < -0.1 || q0.value() > 0.1" "q0.value() < -0.1 || q0.value() > 0.2"
try FieldOrbit $m "if q0.value() < 0.0 { -q0 } else { q0 }.acos()" "if q0.value() < 0.0 { q0 } else { q0 }.acos()"
try FieldOrbit $m "if sine.value() == 0.0 {" "if sine.is_zero() {"
try FieldOrbit $m "if q0.value() < 0.0 { inverse } else { -inverse }" "if q0.value() <= 0.0 { inverse } else { -inverse }"
try FieldOrbit $m "(q00 + q.square()) * 2.0 - 1.0" "q00 * 2.0 - 1.0 + q.square() * 2.0"
try FieldOrbit $m "let turned = |a: f64, b: T, q: T| (q0 * (q0 * a - b) + s * q) * 2.0 - a;" "let turned = |a: f64, b: T, q: T| (q0 * (q0 * a - b) + q * s) * 2.0 - T::from(a) * 1.0000000000000002;"
m=src/math/field_vector.rs
try FieldOrbit $m "Self(parts(v).map(|c| T::ZERO + c))" "Self(parts(v).map(T::from))"
try FieldOrbit $m "Self([ca * cd, sa * cd, sd])" "Self([ca * cd, sa * cd, sa])"
try FieldOrbit $m "T::weighted::<false>(&[(a, x), (b, y), (c, z)])" "x * a + y * b + z * c"
try FieldOrbit $m "T::weighted::<false>(&[(v.x, z), (-v.z, x)])" "z * v.x - x * v.z"
try FieldOrbit $m "(self.0[2] / self.norm()).asin()" "(self.0[2] * self.norm().inverse()).asin()"
try FieldOrbit $m "n.value() * 0.9999" "n.value() * 0.999"
try FieldOrbit $m "if dot.value() >= 0.0 { a }" "if dot.value() != 0.0 { a }"
try FieldOrbit $m "share.value() < 0.0 - LITTLE" "share.value() < 0.0"
try FieldOrbit $m "share.value() > 1.0 + LITTLE" "share.value() >= 1.0 + LITTLE * 2.0"
m=src/math/field_lu.rs
try FieldOrbit $m "if size > largest" "if size > largest * 1.0001"
try FieldOrbit $m "m[best][column].is_zero()" "m[best][column].value() == 0.5"
try FieldOrbit $m "x[column] / self.factors[column][column]" "x[column] * self.factors[column][column].inverse()"
m=src/math/plain.rs
try FieldOrbit $m "const VARIES: bool = true" "const VARIES: bool = false"
m=src/orbits/field/elements.rs
try FieldOrbit $m "- T::from(std::f64::consts::PI)).value().abs() < 1.0e-10" "- T::from(std::f64::consts::PI)).value().abs() < 1.0e-12"
try FieldOrbit $m "turn(self.variables, e.value() > 1.0, [" "turn(self.variables, e.value() > 1.01, ["
try FieldOrbit $m "let x = w + node; return" "let x = node - w; return"
try FieldOrbit $m "[e * c - ey * s, ey * c + e * s]" "[e * c - ey * s, ey * c - e * s]"
try FieldOrbit $m "Scalar::cos(node) * t, Scalar::sin(node) * t" "Scalar::cos(node) * t, Scalar::cos(node) * t"
try FieldOrbit $m "srcp + ci * crsp, si * sw" "srcp + crsp, si * sw"
try FieldOrbit $m "((-e + 1.0) * (e + 1.0)).sqrt()" "(-e * e + 1.0).sqrt()"
try FieldOrbit $m "(mu / a).sqrt() / (-e * c + 1.0)" "(mu / a / (-e * c + 1.0).square()).sqrt()"
try FieldOrbit $m "let f = a * (-e.square() + 1.0);" "let f = a * (-e + 1.0) * (e + 1.0);"
try FieldOrbit $m "speed * (e + c)" "speed * (e - c)"
try FieldOrbit $m "if circular { x * x } else { x.square() }" "x * x * 1.0000000000000002"
try FieldOrbit $m "if circular { -x + 1.0 } else { T::ONE - x }" "-x + 1.0"
try FieldOrbit $m "if circular { hx * 2.0 * hy * h } else { hx * hy * h * 2.0 }" "hx * hy * h * 2.0"
try FieldOrbit $m "if circular { beta * ey * along - s } else { -s + beta * ey * along }" "-s - beta * ey * along"
try FieldOrbit $m "(-share + 2.0), r, share]" "(-share + 2.0), r, share + share * 2e-16]"
try FieldOrbit $m "(-m2 / mu_a + 1.0).sqrt()" "(m2 / mu_a + 1.0).sqrt()"
try FieldOrbit $m "((ce + sh) / (ce - sh)).log() / 2.0" "(sh / ce).atan()"
try FieldOrbit $m "momentum.cross(towards)) / m2.sqrt()" "momentum.unit()?.cross(towards))"
try FieldOrbit $m "y.atan2(x) - truth" "y.atan2(x) - truth * 0.5"
try FieldOrbit $m 'if !(a.value() > 0.0) { return Err(not_closed("FieldCircularOrbit")); }' 'if a.value() < 0.0 { return Err(not_closed("FieldCircularOrbit")); }'
try FieldOrbit $m "let g = se * (-e2 + 1.0).sqrt();" "let g = se * (e2 + 1.0).sqrt();"
try FieldOrbit $m "let ey = scale * (f * y2 - g * x2);" "let ey = scale * (f * y2 + g * x2);"
try FieldOrbit $m "(x2 + ex - se * beta * ey)" "(x2 + ex + se * beta * ey)"
try FieldOrbit $m 'if a.value() < 0.0 { return Err(not_closed("FieldEquinoctialParametersConverter")); }' 'if !(a.value() > 0.0) { return Err(not_closed("FieldEquinoctialParametersConverter")); }'
try FieldOrbit $m "T::ONE / (T::ONE + wz)" "T::ONE / (T::ONE + wz.abs())"
try FieldOrbit $m "-d * wy, d * wx, s.atan2(c)" "-wy / (T::ONE + wz), d * wx, s.atan2(c)"
m=src/orbits/field/jacobian.rs
try FieldOrbit $m "if open { e * c - 1.0 } else" "if open { e * c + 1.0 } else"
try FieldOrbit $m "if open { x - y } else { x + y }" "x + y"
try FieldOrbit $m "- ex * c - ey * s);" "- (ex * c + ey * s));"
try FieldOrbit $m "s * rows[1][j] - c * rows[2][j]" "s * rows[1][j] + c * rows[2][j]"
try FieldOrbit $m "(ex * es / width - ey + s * more) / t" "(ex * es / width + ey + s * more) / t"
try FieldOrbit $m "(ey * es / width + ex - c * more) / t" "(ey * es / width + ex - c * width) / t"
try FieldOrbit $m "(t + (ec * more - e2)) / t" "(t + (ec * width - e2)) / t"
try FieldOrbit $m "[c * v2 / (r * mu), s / sma" "[c * v2 / r / mu, s / sma"
try FieldOrbit $m "c * half * r, -factor" "c * r / mu, -factor"
try FieldOrbit $m "-s * v2 / (e * r * mu)" "s * v2 / (e * r * mu)"
try FieldOrbit $m "let t3 = rec * (c - e) * vz" "let t3 = rec * (c + e) * vz"
try FieldOrbit $m "let i3 = i1 * mz * e / open;" "let i3 = i1 * mz / open;"
try FieldOrbit $m "[cw / si, -sw / si]" "[cw / si, sw / si]"
try FieldOrbit $m "(a * mu * open * si * si).inverse()" "(a * mu * open * si).inverse()"
try FieldOrbit $m "let of_m = [r / a, -s];" "let of_m = [r / a, s];"
try FieldOrbit $m "[by_q, -q / size * by_q]" "[by_q, q / size * by_q]"
try FieldOrbit $m "let w4 = w3 * rec;" "let w4 = -w3 * rec;"
try FieldOrbit $m "let c = (q - r) / re2;" "let c = (q + r) / re2;"
try FieldOrbit $m "(m.square() + size * mu).sqrt().inverse()" "(m.square() - size * mu).sqrt().inverse()"
try FieldOrbit $m "-e / (r / size + 1.0)" "-e / (r / size)"
try FieldOrbit $m "let ratio = width * beta;" "let ratio = width / beta;"
try FieldOrbit $m "c1 * dx * dy - c2 * ey * x" "c1 * dx * dy + c2 * ey * x"
try FieldOrbit $m "let d3 = (hx * y - hy * x) / sma;" "let d3 = (hx * y + hy * x) / sma;"
try FieldOrbit $m "ex * beta, -ey * beta, d3]" "ex * beta, ey * beta, d3]"
try FieldOrbit $m "-(r / a) + 1.0;" "(a - r) / a;"
try FieldOrbit $m "[sn / si, cn / si]" "[sn / si, -cn / si]"
try FieldOrbit $m "let f1 = a_r2 * (ec - e2);" "let f1 = a_r2 * (ec + e2);"
try FieldOrbit $m "u * ey - w * ex + es" "u * ey + w * ex + es"
try FieldOrbit $m "es * (m1 + 1.0 - (a_r + 1.0) * m2)" "es * (m1 + 1.0 - a_r * m2)"
m=src/orbits/field.rs
try FieldOrbit $m "(r2 * r2.sqrt()).inverse() * -mu) }" "(r2 * r2.sqrt()).inverse() * mu) }"
try FieldOrbit $m "((a + PI - center) / TAU)" "((a - center) / TAU)"
try FieldOrbit $m "mu / size } else { size.inverse() * mu }" "size.inverse() * mu } else { size.inverse() * mu }"
try FieldOrbit $m "if kind == Anomaly::Eccentric { n * k / open }" "if kind == Anomaly::Eccentric { n / open }"
try FieldOrbit $m "{ let k = ex * c + 1.0 + ey * s; n * k * k }" "{ n * (T::ONE + ex * c + ey * s).square() }"
try FieldOrbit $m "const TOLERANCE: f64 = 1e-15" "const TOLERANCE: f64 = 5e-15"
try FieldOrbit $m "if (a * (-x + 1.0)).value() < 0.0 {" "if (a * (-x + 1.0)).value() <= 0.0 {"
try FieldOrbit $m "y.value() * y.value() >= 1.0" "y.value() * y.value() > 1.5"
try FieldOrbit $m "if (e * Scalar::cos(truth) + 1.0).value() <= 0.0 {" "if (e * Scalar::cos(truth) + 1.0).value() <= -0.1 {"
try FieldOrbit $m "if let Variables::Keplerian(_) = variables { Anomaly::Eccentric } else { Anomaly::True }" "Anomaly::True"
try FieldOrbit $m "if p == Vector3::ZERO && matches!(variables, Variables::Cartesian | Variables::Keplerian(_)) && !(a.scale(p.norm_sq()).norm() < mu.value() * 1e-9) {
            return Err(Hipparchus::CannotNormalizeAZeroNormVector.into());
        }" ""
try FieldOrbit $m "- place.position.by((r2.sqrt() * r2).inverse() * -mu);" "- place.position.by((r2.sqrt() * r2).inverse() * mu);"
try FieldOrbit $m "orbit.mean_motion_of(elements.values[0]) + dx * x + dy * y + dz * z" "dx * x + dy * y + dz * z + orbit.mean_motion_of(elements.values[0])"
try FieldOrbit $m "turn(from, self.values[0].value() < 0.0, [" "turn(from, self.values[1].value() > 1.0, ["
try FieldOrbit $m "+ place.position.by(self.mu / (r.square() * r))" "- place.position.by(self.mu / (r.square() * r))"
try FieldOrbit $m "- self.mean_motion();" ";"
try FieldOrbit $m "/ self.semi_major_axis() * -1.5 }" "/ self.semi_major_axis() * 1.5 }"
try FieldOrbit $m "x * x + y * y == 0.0 && z < 0.0 }" "x * x + y * y == 0.0 && z > 0.0 }"
try FieldOrbit $m "_ => Scalar::sin(node) * (i * 0.5).tan()," "_ => Scalar::sin(node) * i.tan(),"
try FieldOrbit $m "|| d[1] - y[2] * d[4], ||" "|| d[1] + y[2] * d[4], ||"
try FieldOrbit $m "(h2.sqrt() * (h2 + 1.0))" "(h2.sqrt() * h2 + h2.sqrt())"
try FieldOrbit $m "let ce = share - 1.0;
                (ce" "let ce = share;
                (ce"
try FieldOrbit $m "let _ = orbit.equinoctial.set(Box::new(self.clone()));" ""
try FieldOrbit $m "if h.value() == 0.0 { node.sin_cos() } else { (hy / h, hx / h) }" "node.sin_cos()"
try FieldOrbit $m "let node = (hx * dy - hy * dx) / h2;" "let node = (hx * dy + hy * dx) / h2;"
try FieldOrbit $m "Variables::Keplerian(_) => 3, Variables::Circular(_) => 4, _ => 5" "Variables::Keplerian(_) => 4, Variables::Circular(_) => 4, _ => 5"
try FieldOrbit $m "return Self::with_rates(self.elements(), self.rates, self.at, self.mu);" "return Self::new(self.elements(), self.at, self.mu);"
try FieldOrbit $m "ahead(|n| n * seconds, at)" "ahead(|n| n * seconds * 1.0000000000000002, at)"
try FieldOrbit $m "{ change + mean } else { mean + change }" "{ mean + change } else { mean - change }"
try FieldOrbit $m "extra.scale(dt.square() / 2.0) + place.position;" "extra.scale(dt.square()) + place.position;"
try FieldOrbit $m "let acceleration = extra + place.position.by" "let acceleration = extra + position.by"
try FieldOrbit $m "at.since(&self.at) - offset.to_f64()" "at.since(&self.at) * 0.0"
try FieldOrbit $m "Variables::Cartesian | Variables::Equinoctial(_) => !self.forced, _ => false" "Variables::Cartesian => !self.forced, _ => false"
try FieldOrbit $m "if judge { orbit.forced" "if !judge { orbit.forced"
m=src/orbits/orbit.rs
try FieldOrbit $m "if (i - PI).abs() < 1.0e-10 { f64::NAN } else" "if false { 0.0 } else"
try FieldOrbit $m "} else if i > 2 && backward { f64::NAN } else" "} else"
try FieldOrbit $m "{ mean_motion(y[0], mu) } else { (mu / y[0]).sqrt() / y[0] }" "{ mean_motion(y[0], mu) } else { mean_motion(y[0], mu) }"
m=src/coordinates/interpolation.rs
try FieldOrbit $m "&s.place.parts().map(|v| v.0)[..=derivatives]" "&s.place.parts().map(|v| v.0)[..=derivatives.min(1)]"
try FieldOrbit $m "s.at.since(at), &s.place" "T::from(s.at.since(at).value()), &s.place"
try FieldOrbit $m ".at(*at))
    }
}

impl<T: Scalar> StampedTurn<T>" ".at(at.date.into()))
    }
}

impl<T: Scalar> StampedTurn<T>"
try FieldOrbit $m "2.0 * PI / n as f64" "PI / n as f64"
try FieldOrbit $m "1.0 - 1.0e-4" "1.0 - 1.0e-6"
try FieldOrbit $m "near.iter().fold(Triple::ZERO, |sum, s| sum + s.turn.rate)" "near.iter().rev().fold(Triple::ZERO, |sum, s| sum + s.turn.rate)"
try FieldOrbit $m "derivatives > 0 {" "derivatives > 1 {"
try FieldOrbit $m "1.0 / (n as f64 - 1.0)" "1.0 / n as f64"
try FieldOrbit $m "s.turn.without(uniform.shifted_by(dt))" "s.turn.without(uniform.shifted_by(T::from(dt.value())))"
try FieldOrbit $m ".value() * sign);" ".value());"
try FieldOrbit $m "q[0].value() * sign < limit" "q[0].value() < limit"
try FieldOrbit $m "uniform.after(FieldTurn::uniform(aside, Triple::ZERO))" "FieldTurn::uniform(aside, Triple::ZERO).after(uniform)"
try FieldOrbit $m "for _ in 0..n + 2" "for _ in 0..1"
try FieldOrbit $m ".after(uniform).at(*at)" ".at(*at)"
m=src/coordinates/absolute.rs
try FieldOrbit $m "end.stamped.place - start.stamped.place" "start.stamped.place - end.stamped.place"
try FieldOrbit $m "b.frame == self.frame" "b.frame == b.frame"
try FieldOrbit $m "dt / 2.0" "dt"
try FieldOrbit $m "if dt.is_zero() { position } else" "if false { position } else"
try FieldOrbit $m ".shifted_by(at.since(&self.stamped.at).addendum())" ""
m=src/orbits/field/interpolation.rs
try FieldOrbit $m "a.mu.value() != b.mu.value()" "a.mu.value().is_nan()"
try FieldOrbit $m "found.place, *at, mu" "found.place, *at, T::from(mu.value())"
try FieldOrbit $m "near.iter().all(|orbit| orbit.forced)" "near.iter().any(|orbit| orbit.forced)"
try FieldOrbit $m "orbit.angle_rate(Anomaly::Mean)?" "orbit.mean_motion()"
try FieldOrbit $m "normalize_angle(y[5], ahead)" "normalize_angle(y[5], before[5])"
try FieldOrbit $m "Variables::Keplerian(_) => 3..5" "Variables::Keplerian(_) => 4..5"
try FieldOrbit $m "Variables::Circular(_) => 4..5" "Variables::Circular(_) => 0..0"
m=src/time/spans.rs
try FieldOrbit $m "|l| l.0.is_before_or_equal_to(at)" "|l| l.0.is_before(at)"
try FieldOrbit $m "self.later[k - 1].0 == *at" "self.later[k - 1].0.date == at.date"
try FieldOrbit $m "if erase { self.later.truncate(k); }" ""
try FieldOrbit $m "self.first = self.later[k - 1].1.clone();" ""
try FieldOrbit $m "if there { *self.get_mut(k - 1) = value; } else {" "{"
try FieldOrbit $m "if last > k { self.later.drain(k..last); }" ""
try FieldOrbit $m "[(from, value), after]" "[(to, value), after]"
try FieldOrbit $m "take_while(|l| l.0.is_before_or_equal_to(to))" "take_while(|l| l.0.is_before(to))"
unset CASES
# frames that messages name, and what messages give in them
m=src/ccsds/frames.rs
try CcsdsFrames $m '"LVLH_ROTATING" => "LVLH_CCSDS"' '"LVLH_ROTATING" => "LVLH"'
try CcsdsFrames $m '"RSW_ROTATING" => "QSW"' '"RSW_ROTATING" => "QSW_INERTIAL"'
try CcsdsFrames $m '"TNW_INERTIAL" | "TNW" => "TNW_INERTIAL"' '"TNW_INERTIAL" | "TNW" => "TNW"'
try CcsdsFrames $m '"VNC_ROTATING" => "VNC"' '"VNC_ROTATING" => "VNC_INERTIAL"'
try CcsdsFrames $m '"EARTH BARYCENTER" | "EMB"' '"EARTH BARYCENTER"'
try CcsdsFrames $m "BodyFrame::new(center, axes)" "BodyFrame::new(center, BodyAxes::Icrf)"
try CcsdsFrames $m "if name.kind != Celestial =>" "if false =>"
try CcsdsFrames $m '"ICRF" => return self.body(tree, bodies::Center::SolarSystem' '"ICRF" => return self.body(tree, bodies::Center::Earth'
try CcsdsFrames $m '"MCI" => return self.body(tree, bodies::Center::Mars, BodyAxes::Equator)' '"MCI" => return self.body(tree, bodies::Center::Mars, BodyAxes::Icrf)'
try CcsdsFrames $m '"GRC" => EarthFrame::ItrfEquinox' '"GRC" => EarthFrame::Realization(ItrfVersion::I2020)'
try CcsdsFrames $m '"WGS84" => EarthFrame::Realization(ItrfVersion::I2020)' '"WGS84" => EarthFrame::Realization(ItrfVersion::I2014)'
try CcsdsFrames $m '"GTOD" | "TDR" => EarthFrame::Gtod' '"GTOD" | "TDR" => EarthFrame::Tod'
try CcsdsFrames $m 'n.name != "ICRF" || n.kind != Celestial' 'true'
try CcsdsFrames $m 'if name.name == "MCI" { Mars } else { Earth }' 'Earth'
try CcsdsFrames $m "let origin = self.body(tree, body, BodyAxes::Icrf)?" "let origin = self.body(tree, body, BodyAxes::Equator)?"
try CcsdsFrames $m "let inertial = tree.is_inertial(axes);" "let inertial = true;"
try CcsdsFrames $m "m.center == center.name && m.axes == name.name" "m.axes == name.name"
try CcsdsFrames $m "map_or(above, |m| m.twin)" "map_or(above, |m| m.frame)"
try CcsdsFrames $m 'body.name(), tree.name(axes)' 'center.name, tree.name(axes)'
try CcsdsFrames $m 'if celestial_frame(name).as_deref() == Some(name) { return Some(name.into()); }' ''
try CcsdsFrames $m '"Mars/inertial" => "MCI",' ''
try CcsdsFrames $m '_ if itrf && name.contains("Equinox") => "GRC",' ''
try CcsdsFrames $m 'None if itrf && name.contains("CIO") => "ITRF2014",' ''
try CcsdsFrames $m 'None if name.ends_with("/ICRF") => "ICRF",' ''
try CcsdsFrames $m '"ICRF" => "SOLAR SYSTEM BARYCENTER".into(),' ''
try CcsdsFrames $m '_ if tree.is_predefined(frame) => "EARTH".into(),' ''
try CcsdsFrames $m '.filter(|n| !n.is_empty())' ''
try CcsdsFrames $m "if frame == pivot { change } else { change.inverse() }" "change.inverse()"
try CcsdsFrames $m "[change.inverse(), change.inverse().inverse()]" "[change.inverse(), change]"
try CcsdsFrames $m "attitude.after(axes.motion(p, v, a))" "axes.motion(p, v, a).after(attitude)"
try CcsdsFrames $m "Ok(tree.attitude(attitude, outer, to, date))" "Ok(attitude)"
try CcsdsFrames $m "if !tree.is_inertial(frame) { return Err" "if false { return Err"
try CcsdsFrames $m "self.own_mu().unwrap_or(mu)" "mu"
try CcsdsFrames $m "(Some(k), _) if !cartesian" "(Some(k), _) if true"
try CcsdsFrames $m '.or(self.metadata.frame("REF_FRAME")) }' '}'
m=src/covariance/frames.rs
try CcsdsFrames $m "if !inertial(a) && variables != Cartesian => return Err(no_elements(variables))," "if false => return Err(no_elements(variables)),"
try CcsdsFrames $m "if a == b => (*covariance, from)" "if false => (*covariance, from)"
try CcsdsFrames $m "let variables = if inertial(b) { variables } else { Cartesian };" ""
try CcsdsFrames $m "(between(covariance, a, home), home) }" "(*covariance, home) }"
try CcsdsFrames $m "let at = if inertial(b) { b } else { home };" "let at = home;"
try CcsdsFrames $m "if at == b { c } else { between(&c, home, b) }" "c"
try CcsdsFrames $m "&into(axes, at)?.inverse().jacobian()" "&into(axes, at)?.jacobian()"
m=src/ephemeris/frames.rs
try CcsdsFrames $m "Ok([frame, names.inertial(tree, frame)])" "Ok([frame, crate::frames::Tree::GCRF])"
try CcsdsFrames $m "if self.alone { (frame, state[0]) } else" ""
try CcsdsFrames $m "if self.alone { (frame, state) } else" ""
try CcsdsFrames $m "(self.frames[0][1], tree.state" "(inertial, tree.state"
try CcsdsFrames $m "own.as_ref().unwrap_or(&self.frame).clone()" "self.frame.clone()"
try CcsdsFrames $m "if own.is_some() {" "if own.is_none() {"
try CcsdsFrames src/ephemeris/mod.rs "self.spans.partition_point(|s| s.0 <= date).saturating_sub(1)" "0"
try CcsdsFrames src/lof.rs "if self.inertial { still } else { FullTransform" "if false { still } else { FullTransform"
try CcsdsFrames src/lof.rs "FullTransform { velocity: -v, acceleration: -a, ..still }" "FullTransform { velocity: -v, ..still }"
m=src/ephemeris/frames.rs
try EphemerisFrames $m "find(|e| e.eop.conventions == conventions)" "find(|_| true)"
try EphemerisFrames $m "tree.uncorrected(Conventions::Iers2010, EarthFrame::Mod)" "tree.uncorrected(Conventions::Iers1996, EarthFrame::Mod)"
try EphemerisFrames $m "from.earth(tree, EarthFrame::Tod, Conventions::Iers1996)" "from.earth(tree, EarthFrame::Tod, Conventions::Iers2010)"
try EphemerisFrames $m "from.earth(tree, EarthFrame::Gtod, Conventions::Iers2010)" "from.earth(tree, EarthFrame::Tod, Conventions::Iers2010)"
try EphemerisFrames $m "BodyFrame::new(bodies::Center::Sun, BodyAxes::Equator)" "BodyFrame::new(bodies::Center::Sun, BodyAxes::Icrf)"
try EphemerisFrames $m "Self::Teme => tree.teme()" "Self::Teme => Tree::GCRF"
try EphemerisFrames $m "Self::Eme2000 => tree.uncorrected(Conventions::Iers2010, EarthFrame::Eme2000)" "Self::Eme2000 => Tree::GCRF"
try EphemerisFrames $m "let frame = self.segments[segment].frame.place(tree, from)?;
        Ok([frame, inertial_above(tree, frame)])" "let frame = self.segments[segment].frame.place(tree, from)?;
        Ok([frame, Tree::GCRF])"
try EphemerisFrames $m '"IGC", "SLR"]' '"SLR"]'
try EphemerisFrames $m '"IER", "ITR"' '"ITR"'
try EphemerisFrames $m "let upper = self.frame.to_uppercase();" "let upper = self.frame.as_str();"
try EphemerisFrames $m "..2003 => Conventions::Iers1996" "..2000 => Conventions::Iers1996"
try EphemerisFrames $m "..2010 => Conventions::Iers2003" "..2005 => Conventions::Iers2003"
try EphemerisFrames $m '"EME00" | "EME2K"' '"EME00"'
try EphemerisFrames $m 'match self.frame.as_str() { "GCRF"' 'match upper.as_str() { "GCRF"'
try EphemerisFrames $m "frames: vec![[frame, inertial_above(tree, frame)]]" "frames: vec![[frame, frame]]"
try EphemerisFrames $m "for s in &found.segments {" "for s in found.segments.iter().take(1) {"
try EphemerisFrames src/ephemeris/cpf.rs "1 => Frame::Tod, 2 => Frame::Mod" "1 => Frame::Mod, 2 => Frame::Tod"
try EphemerisFrames src/ephemeris/iirv.rs "1 => Frame::Gtod" "1 => Frame::Itrf"
try EphemerisFrames src/ephemeris/iirv.rs "7 => Frame::Sun" "7 => Frame::Gcrf"
try EphemerisFrames src/ephemeris/iirv.rs '2 => "Geocentric mean of 1950.0 (B1950.0)", 3 => "B1950.0"' '3 => "Geocentric mean of 1950.0 (B1950.0)", 2 => "B1950.0"'
try EphemerisFrames src/ephemeris/stk.rs '"trueofdate" => Frame::Tod' '"trueofdate" => Frame::Mod'
try EphemerisFrames src/ephemeris/stk.rs '"meanofdate" => Frame::Mod' '"meanofdate" => Frame::Tod'
try EphemerisFile src/ccsds/token.rs "t.unit.filter(|_| t.units != Units::Standard).unwrap_or(standard)" "standard"

# messages in the rarer time systems, and dates that count from an event
t=src/ccsds/times.rs
try MessageTimes $t '"UT1" => TimeScale::Ut1(earth()?)' '"UT1" => TimeScale::Known(Scale::Utc(self.utc))'
try MessageTimes $t '"UT1" => TimeScale::Ut1(earth()?)' '"UT1" => TimeScale::Gmst(earth()?)'
try MessageTimes $t '"GMST" => TimeScale::Gmst(earth()?)' '"GMST" => TimeScale::Ut1(earth()?)'
try MessageTimes $t '"SCLK" => satellite(counter)?' '"SCLK" => satellite(Counter::PLAIN)?'
try MessageTimes $t '"MET" | "MRT" => satellite(Counter::PLAIN)?' '"MET" | "MRT" => TimeScale::Known(Scale::Utc(self.utc))'
try MessageTimes $t '"TCG" => TimeScale::Known(Scale::Tcg)' '"TCG" => TimeScale::Known(Scale::Tt)'
try MessageTimes $t '"TCB" => TimeScale::Known(Scale::Tcb)' '"TCB" => TimeScale::Known(Scale::Tdb)'
try MessageTimes $t "&& !text.contains('T')" "&& !text.contains(':')"
try MessageTimes $t "(t.minute - from_utc)" "t.minute"
try MessageTimes $t "date.date.j2000_day() as i64 - first.date.j2000_day() as i64" "date.date.j2000_day() as i64"
try MessageTimes $t "days as f64 + (seconds(&date, from_utc) - seconds(&first, 0)).to_f64()" "days as f64 + seconds(&date, from_utc).to_f64() - seconds(&first, 0).to_f64()"
try MessageTimes $t "let since = (shown - counter.start) / (1.0 + counter.drift)" "let since = shown - counter.start"
try MessageTimes $t "let since = (shown - counter.start) / (1.0 + counter.drift)" "let since = (shown - counter.start) * (1.0 - counter.drift)"
try MessageTimes $t "TimeOffset::from_f64(counter.start) + TimeOffset::from_f64(counter.drift * since)" "TimeOffset::from_f64(counter.start + counter.drift * since)"
try MessageTimes $t "naive.shifted_exact(-(utc.offset_from_tai(origin)" "naive.shifted_exact(-(utc.offset_from_tai(naive)"
try MessageTimes $t "utc.offset_from_tai(origin) + TimeOffset::from_f64(counter.start) + TimeOffset::from_f64(counter.drift * date.since(origin))" "utc.offset_from_tai(date) + TimeOffset::from_f64(counter.start) + TimeOffset::from_f64(counter.drift * date.since(origin))"
try MessageTimes $t "TimeOffset::from_f64(counter.drift * date.since(origin))" "TimeOffset::from_f64((1.0 + counter.drift) * date.since(origin) - date.since(origin))"
try MessageTimes $t "{ (seconds - counter.start) / (1.0 + counter.drift) }" "{ seconds }"
try MessageTimes $t "{ (seconds - counter.start) / (1.0 + counter.drift) }" "{ seconds / (1.0 + counter.drift) }"
try MessageTimes $t "Some(counter.start + (1.0 + counter.drift) * date.since(origin))" "Some(date.since(origin))"
try MessageTimes $t "Some(counter.start + (1.0 + counter.drift) * date.since(origin))" "Some(counter.start + date.since(origin) + counter.drift * date.since(origin))"
try MessageTimes $t "if !seconds.is_nan() { return" "if true { return"
t=src/ccsds/block.rs
try MessageTimes $t "origin: reads.times.mission, counter" "origin: None, counter"
try MessageTimes src/ccsds/aem.rs "(self.layout, self.clock) = (None, None);" "self.layout = None;"
t=src/ccsds/ocm.rs
try MessageTimes $t 'metadata.number("SCLK_SEC_PER_SI_SEC").unwrap_or(f64::NAN) - 1.0' 'metadata.number("SCLK_SEC_PER_SI_SEC").unwrap_or(f64::NAN)'
try MessageTimes $t "Field::Offset => out.push_shown(epoch)" "Field::Offset => out.push_date(epoch)"
t=src/ccsds/write.rs
try MessageTimes $t '"EPOCH_TZERO" | "MAN_EPOCH_START" => true' '"EPOCH_TZERO" => true'
try MessageTimes $t '"OD_EPOCH" => false' '"OD_EPOCH" => true'
try MessageTimes $t '"EPOCH" => !self.counted' '"EPOCH" => true'
try MessageTimes $t '"EPOCH" => !self.counted' '"EPOCH" => false'
try MessageTimes $t 'matches!(format.root, "oem" | "aem" | "apm")' 'matches!(format.root, "oem" | "aem" | "apm" | "opm")'
try MessageTimes $t "self.time_system(name, self.times.mission, Counter::PLAIN)" "self.time_system(name, None, Counter::PLAIN)"
t=src/ccsds/stream.rs
try MessageTimes $t "out.mission_time(m.time_system)?;" 'out.mission_time("UTC")?;'
t=src/ephemeris/oem_writer.rs
try MessageTimes $t "out.mission_time(m.time_system)?;" 'out.mission_time("UTC")?;'

# orbits between the lines of an OCM
o=src/ccsds/ocm_states.rs
try OcmStates $o 'Some("CARTP") => 0' 'Some("CARTP") => 1'
try OcmStates $o 'Some("CARTPVA") => 2' 'Some("CARTPVA") => 1'
try OcmStates $o 'Some("CARTPVA") => 2, _ => 1' 'Some("CARTPVA") => 2, _ => 2'
try OcmStates $o 'unwrap_or(3) as i64 + 1' 'unwrap_or(3) as i64'
try OcmStates $o '(t.epochs.first(), t.epochs.last())' '(t.epochs.iter().min(), t.epochs.iter().max())'
try OcmStates $o '"OBJECT_NAME", "INTERNATIONAL_DESIGNATOR", "OBJECT_DESIGNATOR"' '"OBJECT_NAME", "OBJECT_DESIGNATOR", "INTERNATIONAL_DESIGNATOR"'
try OcmStates $o 'unwrap_or("UNKNOWN")' 'unwrap_or_default()'
try OcmStates $o 'names.states(tree, &self.trajectories[trajectory].metadata)' 'names.states(tree, &self.trajectories[0].metadata)'
try OcmStates $o 'Ok([frame, names.inertial(tree, frame)])' 'Ok([frame, frame])'
try OcmStates $o 'Geodetic::normalized(latitude, longitude, altitude)' 'Geodetic { latitude, longitude, altitude }'
try OcmStates $o '[speed * cb * sa, speed * cb * ca, speed * sb]' '[speed * (cb * sa), speed * (cb * ca), speed * sb]'
try OcmStates $o 'Vector3::combine([speed * cb * sa, speed * cb * ca, speed * sb], [g.east(), g.north(), g.zenith()])' 'g.east().scale(speed * cb * sa) + g.north().scale(speed * cb * ca) + g.zenith().scale(speed * sb)'
try OcmStates $o 'fast::sin_cos(above)' 'above.sin_cos()'
try OcmStates src/ccsds/ocm.rs 'let mu = self.given_mu;' 'let mu = self.mu;'
try OcmStates src/ccsds/ocm.rs '(size / (1.0 - (ex * ex + ey * ey)), Anomaly::True)' '(size / (1.0 - ex * ex - ey * ey), Anomaly::True)'
try OcmStates src/ccsds/ocm.rs 'if sense < 0.0 { return Err' 'if false { return Err'

# what is missing, repeated or out of place in ephemeris files and messages
m=src/ephemeris/oem.rs
try EphemerisFile $m "if self.block.is_some() { self.end_data()?; }" "if self.draft.is_some() { self.end_data()?; }"
try EphemerisFile $m "(self.matrix, self.in_covariance) = (None, false);" "self.matrix = None;"
try EphemerisFile $m "if k > 5 && without_acceleration { 0.0 }" "if k > 5 { 0.0 }"
try EphemerisFile $m "if j <= i { f64::NAN } else { 0.0 }" "f64::NAN"
try EphemerisFile src/ephemeris/oem_writer.rs "if v.is_nan() { return Err(unwritten(name)); }" ""
m=src/ephemeris/cpf.rs
try EphemerisFile $m "if !known { continue; }" 'if !known { return Err("unknown".into()); }'
try EphemerisFile $m "series.iter().position(|s| s.id == header.ilrs_id)" "(!series.is_empty()).then_some(0)"
try EphemerisFile $m "series.iter_mut().find(|s| s.id == header.ilrs_id).and_then(" "series.last_mut().and_then("
try EphemerisFile $m "self.file.satellites.iter().find(|s| s.id == self.header.ilrs_id)" "self.file.satellites.first()"
m=src/ephemeris/stk.rs
try EphemerisFile $m "if self.announced == Some(self.count) { return Some(()); }" ""
try EphemerisFile $m "Part::States(rows) if reader.begun &&" "Part::States(rows) if reader.count > 0 &&"
try EphemerisFile $m "*row = fields.vector(3 * k + 1, self.unit)?;" "*row = fields.vector(3 * k + 1, self.unit).unwrap_or_default();"
m=src/ephemeris/iirv.rs
try EphemerisFile $m "match (n..6).find_map(" "match (n..=n).find_map("
try EphemerisFile $m ".nth(2).ok_or_else(|| Error::new(Orekit::NotEnoughData, [line.encode_utf16().count().into()]))?" ".nth(2).unwrap_or((0, ' '))"
try EphemerisFile $m 'sum.parse::<i32>().map_err(|_| Error::unchecked("a checksum that is not a number"))? as i64 != checksum(text)' "sum.parse::<i32>().is_ok_and(|s| s as i64 != checksum(text))"
try EphemerisFile $m "short |= n == 0 && vectors.len() == 1 && " "short |= n == 0 && "
try EphemerisFile $m "source: old.source, class: old.class, origin: old.origin, routing: old.routing, ..own" "source: old.source, ..own"
try EphemerisFile $m "find(|o| o.0 == vector)" "find(|o| o.0 >= vector)"
try EphemerisFile $m "after[1..].chars().take(4).collect()" "after[1..].into()"
try EphemerisFile $m "if settings.routing.len() < 4 {" "if false {"
CASES="30 0 AEM"
m=src/ccsds/aem.rs
try Ccsds $m "None if rate => return Ok(true)," 'None if rate => return Err("no place".into()),'
try Ccsds $m "let Some(order) = layout.order else { return Ok(true) };" 'let order = layout.order.ok_or("no order")?;'
try Ccsds $m "        (self.epochs, self.values) = Default::default();" ""
try Ccsds $m "closed: !before.series.epochs.is_empty()" "closed: false"
CASES="30 0 ACM"
m=src/ccsds/acm.rs
try Ccsds $m "for k in INERTIA { if p.get(k).is_none() { p.set(k, Value::Number(0.0)); } }" ""
try Ccsds $m "m.set(\"MAN_BEGIN_TIME\", Value::Number(0.0));" ""
try Ccsds $m "(Some(Block::new(&DETERMINATION)), Vec::new())" "(Some(Block::new(&DETERMINATION)), std::mem::take(&mut self.sensors))"
try Ccsds $m "if INERTIA.iter().any(|k| p.get(k).is_some()) && let Some(k) = INERTIA.iter().find(|k| p.number(k).is_none()) { return Err(unwritten(k)); }" ""
try Ccsds $m "words(line).nth(fields.len())" "words(line).nth(fields.len() + 1)"
try Ccsds $m "self.histories[part].last().filter(|_| part == 0).cloned()" "None"
CASES="30 0 OCM"
m=src/ccsds/ocm.rs
try Ccsds $m "self.histories[part].last().filter(|_| part == TRAJECTORIES).cloned()" "self.histories[part].last().cloned()"
try Ccsds $m "is_some_and(|f| f.kind != Spacecraft) { history.metadata.clear(\"DC_BODY_FRAME\"); }" "is_some_and(|_| false) { history.metadata.clear(\"DC_BODY_FRAME\"); }"
try Ccsds $m "|h| plan(part, &h.metadata).map(|_| ())" "|h| if part == 2 { plan(part, &h.metadata).map(|_| ()) } else { Ok(()) }"
CASES="30 0 APM"
m=src/ccsds/apm.rs
try Ccsds $m "None => block.notes.closed = closed," "None => {}"
try Ccsds $m 'epoch: self.epoch,' 'epoch: self.epoch.take(),'
try Ccsds $m "maneuvers: self.maneuvers.clone()" "maneuvers: std::mem::take(&mut self.maneuvers)"
try Ccsds $m "out.required(s, names)?; break;" "out.others(s, names); break;"
CASES="30 0 CDM"
m=src/ccsds/cdm.rs
try Ccsds $m "relative.set(\"MISS_DISTANCE\", Value::Number(0.0));" ""
try Ccsds $m "if user.is_some() { for o in &mut self.objects { o.user = user.clone(); } }" "if user.is_some() { for o in &mut self.objects { if o.user.is_none() { o.user = user.clone(); } } }"
CASES="30 0 NDM"
try Ccsds src/ccsds/ndm.rs "if bytes.iter().all(|b| *b <= b' ') { return Ok(Self::default()); }" ""
CASES="30 0 TDM"
m=src/ccsds/tdm.rs
try Ccsds $m "(self.comments, self.pending) = (Comments::default(), None);" "self.pending = None;"
try Ccsds $m "(self.kinds, self.epochs, self.values) = Default::default();" ""
CASES="30 0 OCM"
try Ccsds src/ccsds/ocm.rs "let any_trajectory = open.is_some() || " "let any_trajectory = "
try Ccsds src/ccsds/ocm.rs "open.map_or(Ok(()), |(h, _)| check_body(&h.metadata))?;" ""
CASES="30 0 CDM"
try Ccsds src/ccsds/block.rs "if !context.known && !plain {" "if false {"
unset CASES
CASES="400 4"
m=src/measurements/correction/wind_up.rs
try WindUp $m "passage.steps[..1]" "passage.steps[..0]"
try WindUp $m "case.observer.clock.correct(passage.dates[1])" "passage.dates[1]"
try WindUp $m "[self.other.at(other, &[])?, self.own.at(own, &[])?]" "[self.own.at(own, &[])?, self.other.at(other, &[])?]"
try WindUp $m "dipoles, self.angle()" "dipoles, 0.0"
try WindUp $m "self.angle() / TWO_PI" "self.angle() / 6.28319"
try WindUp src/measurements/correction.rs "Self::Antennas(..) | Self::WindUp(_), Kind" "Self::Antennas(..), Kind"
try WindUp src/measurements/correction/ends.rs "Self::WindUp(_) => matches!(sort, Sort::Cycles(_))" "Self::WindUp(_) => true"
m=src/measurements/correction/links.rs
try WindUp $m "&sender(satellite.date)?)? }" "&sender(ends[0].date)?)? }"
try WindUp $m "turning.between(ends, given[0], given[1])" "turning.between(ends, given[1], given[0])"
unset CASES
m=src/random.rs
CASES=20
try Random $m "words[i - n] as i32 as i64" "words[i - n] as i64"
try Random $m "(l >> 30)" "(l >> 29)"
try Random $m "seed.len().min(WORDS)" "seed.len().min(WORDS - 1)"
try Random $m "z0 ^ z1 ^ z1 << 9" "z0 ^ z1 ^ z1 << 8"
try Random $m "v[second] &= 0x8000_0000;" "v[second] &= 0x7fff_ffff;"
try Random $m "(high as u64) << 26" "(high as u64) << 25"
try Random $m "self.spare = Some(size * sin);" ""
try Random $m "Some(size * sin)" "Some(size * cos)"
try Random $m "if left <= small {" "if left < small {"
try Random $m "if r == 0 || order" "if order"
try Random $m "< -small)" "< 0.0)"
try Random $m "c[row * n + own] * c[row * n + own] * inverse_square" "e * e"
try Random $m "> c[order[most] * (n + 1)]" ">= c[order[most] * (n + 1)]"
try Random $m "for k in 0..n { b.swap(r * n + k, most * n + k); }" ""
try Random $m ".take(self.rank)" ".take(self.size())"
try Random $m "fold(mean, |sum, (r, x)| sum + r * x)" "fold(0.0, |sum, (r, x)| sum + r * x) + mean"
CASES=400
m=src/measurements/generation.rs
try Generation $m "{ *v += error; }" "{ *v -= error; }"
try Generation $m "turns.sort_by_key(|t| t.0);" ""
try Generation src/measurements/correction.rs "Moment::new(case.date)" "Moment::new(case.date.shifted(3600.0))"
try Generation src/measurements/correction.rs "axes.apply(ephemeris.velocity_in" "axes.apply_inverse(ephemeris.velocity_in"
unset CASES
# changes of frame with derivatives
CASES="100 changes"
m=src/math/field_line.rs
try FieldTransform $m "if square.value() == 0.0 { return Err(Hipparchus::ZeroNorm); }" ""
try FieldTransform $m "way.by(square.sqrt().inverse())" "way.by(square.inverse().sqrt())"
try FieldTransform $m "-a.dot(way) / square" "-(a.dot(way) / square.sqrt() / square.sqrt())"
try FieldTransform $m "(point - self.origin).dot(self.direction)" "point.dot(self.direction) - self.origin.dot(self.direction)"
try FieldTransform $m "Triple::sum([T::ONE, abscissa], [self.origin, self.direction])" "self.origin + self.direction.by(abscissa)"
try FieldTransform $m "Triple::sum_of([1.0, abscissa], [self.origin, self.direction])" "self.origin + self.direction.times(abscissa)"
m=src/math/field_rotation.rs
try FieldTransform $m "let s = x * q1 + y * q2 + z * q3;" "let s = x * q1 + (y * q2 + z * q3);"
try FieldTransform $m "((a * q0 - b) * q0 + s * q) * 2.0 - a;" "(a * (q0 * q0) - b * q0 + s * q) * 2.0 - a;"
try FieldTransform $m "turned(y, x * q3 - z * q1, q2)" "turned(y, z * q1 - x * q3, q2)"
m=src/frames/field.rs
try FieldTransform $m "const FAR_ALONG: f64 = 1.0e6;" "const FAR_ALONG: f64 = 1.0e5;"
try FieldTransform $m "T::weighted::<false>(&[(p, u), (-q, v)])" "u * p - v * q"
try FieldTransform $m "Triple([x + b.x, y + b.y, z + b.z])" "a + Triple::fixed(b)"
try FieldTransform $m "Self { translation: Triple::fixed(t.translation), rotation: FieldRotation::fixed(t.rotation) }" "Self { translation: Triple([t.translation.x, t.translation.y, t.translation.z].map(T::from)), rotation: FieldRotation::fixed(t.rotation) }"
try FieldTransform $m "self.rotation.apply(self.translation + p)" "self.rotation.apply(self.translation) + self.rotation.apply(p)"
try FieldTransform $m "self.rotation.apply(plus(self.translation, p))" "self.position(Triple::fixed(p))"
try FieldTransform $m "self.rotation.apply_fixed(v)" "self.rotation.apply(Triple::fixed(v))"
try FieldTransform $m "self.rotation.apply(-self.translation)" "-self.rotation.apply(self.translation)"
try FieldTransform $m "translation: -self.rotation.apply(self.translation), rotation" "translation: self.rotation.apply(-self.translation), rotation"
try FieldTransform $m "self.rotation.compose(next.rotation, Convention::FrameTransform)" "next.rotation.compose(self.rotation, Convention::FrameTransform)"
try FieldTransform $m "self.rotation.apply(v + self.velocity) - across" "self.rotation.apply(v) + self.rotation.apply(self.velocity) - across"
try FieldTransform $m "from_fn(|i| oz * m[1][i] - oy * m[2][i])" "from_fn(|i| -(oy * m[2][i] - oz * m[1][i]))"
try FieldTransform $m "from_fn(|i| oy * m[0][i] - ox * m[1][i])" "from_fn(|i| oy * m[0][i] + ox * m[1][i])"
try FieldTransform $m "velocity + rotation.apply_inverse(v + rate.cross(p))" "velocity + rotation.apply_inverse(v) + rotation.apply_inverse(rate.cross(p))"
try FieldTransform $m "rate: next.rate + next.rotation.apply(self.rate)" "rate: next.rate + next.rotation.apply_inverse(self.rate)"
try FieldTransform $m "rotation: back, rate: -back.apply(self.rate)" "rotation: back, rate: back.apply(-self.rate)"
try FieldTransform $m "self.rate.cross(p) - self.rotation.apply(self.velocity)" "-(self.rotation.apply(self.velocity) - self.rate.cross(p))"
try FieldTransform $m "Self { place: self.place.shifted(dt)," "Self { place: self.place.shifted_by(T::from(dt)),"
try FieldTransform $m "Self { place: self.place.shifted_by(dt), turn" "Self { place: FieldPlace { position: self.place.position_shifted_by(dt), ..self.place }, turn"
try FieldTransform $m "place: FieldPlace::new(self.place.position, Triple::ZERO)" "place: FieldPlace::new(self.place.position, self.place.velocity)"
try FieldTransform $m "self.place.acceleration + rotation.apply_inverse(bent)" "self.place.acceleration + rotation.apply(bent)"
try FieldTransform $m "[a, rate.cross(v), acceleration.cross(p), rate.cross(across)]" "[a, rate.cross(v), rate.cross(across), acceleration.cross(p)]"
try FieldTransform $m "position: -p, velocity: across - v" "position: -p, velocity: -(v - across)"
try FieldTransform $m "faster[j][i] + moved[j][i]" "faster[j][i] - moved[j][i]"
try FieldTransform $m "still[j][i] * 2.0" "still[j][i]"
try FieldTransform $m "self.rotation.apply_to(plus(p, self.translation))" "self.rotation.apply_to(p) + self.rotation.apply_to(Triple::fixed(self.translation))"
try FieldTransform $m "rotation.apply_to(plus(p.velocity, self.velocity)) - across" "-(across - rotation.apply_to(plus(p.velocity, self.velocity)))"
try FieldTransform $m "cross(rate, across), cross(acceleration, position)]" "cross(acceleration, position), cross(rate, across)]"
try FieldTransform $m "rotation: self.turn.rotation_shifted_by(dt) }" "rotation: self.turn.rotation }"
# these two show in few cases only
CASES="4000 changes"
try FieldTransform $m "[1.0, 2.0, 1.0, 1.0], [a, rate.cross(v), rate.cross(rate.cross(p)), acceleration.cross(p)]" "[1.0, 2.0, 1.0, 1.0], [a, rate.cross(v), acceleration.cross(p), rate.cross(rate.cross(p))]"
try FieldTransform $m "plus(t.acceleration, a)" "Triple::fixed(a) + t.acceleration"
CASES="200 interpolation"
try FieldTransform $m "&places, at, &rules, conditions.translation - 1" "&places, &at.date.into(), &rules, conditions.translation - 1"
try FieldTransform $m "&turns, at, &rules, conditions.rotation - 1" "&turns, at, &rules, conditions.translation - 1"
CASES="200 generators"
try FieldTransform $m "one(date.shifted(i as f64 * self.step))" "one((0..i).fold(date, |t, _| t.shifted(self.step)))"
try FieldTransform $m "if t > date { return all; }" "if t >= date { return all; }"
try FieldTransform $m "if t < date { all.reverse(); return all; }" "if t <= date { all.reverse(); return all; }"
try FieldTransform $m "all.reverse(); return all;" "return all;"
unset CASES
# frames of the Earth and of the user at dates with derivatives, and those that are interpolated
CASES="20 steps,earth"
e=src/frames/earth/field.rs
try FieldFrame $e "total + match high.next_if" "match high.next_if" 
try FieldFrame $e "Some(&(_, s, c)) => polynomial(s, tc) * sin + polynomial(c, tc) * cos," "Some(&(_, s, c)) => polynomial(c, tc) * cos + polynomial(s, tc) * sin * 1.0000000000000002,"
try FieldFrame $e "total + polynomial(sum.polynomial, tc)" "polynomial(sum.polynomial, tc) + total * 1.0000000000000002"
try FieldFrame $e "node.sin() * (0.00264 * ARC_SECOND) + (node + node).sin() * (0.000063 * ARC_SECOND)" "node.sin() * (0.00264 * ARC_SECOND)"
try FieldFrame $e "if resolution_c7_applies(date.date)" "if true"
try FieldFrame $e "FieldNutation { psi: psi + psi_planets, epsilon: epsilon + epsilon_planets," "FieldNutation { psi: psi + psi_planets, epsilon,"
try FieldFrame $e "[psi + planets, complement]" "[psi, complement]"
try FieldFrame $e "t2 * (cos1 * s(-0.00231) + cos_fd * s(-0.00014))" "t2 * cos1 * s(-0.00231) + t2 * cos_fd * s(-0.00014)"
try FieldFrame $e "a.compose(b.compose(d, c), c)" "a.compose(b, c).compose(d, c)"
try FieldFrame $e "FieldRotation::fixed(bias).compose(turns([(Vector3::PLUS_K, -polynomial(psi, tc))" "FieldRotation::fixed(bias).compose(turns([(Vector3::PLUS_K, polynomial(psi, tc))"
try FieldFrame $e "-(mean + (n.epsilon + dd_epsilon))" "-((mean + n.epsilon) + dd_epsilon)"
try FieldFrame $e "-(n.psi + dd_psi)" "-n.psi"
try FieldFrame $e "about(Vector3::MINUS_I, c.obliquity_at(&self.date), Convention::VectorOperator)" "about(Vector3::PLUS_I, c.obliquity_at(&self.date), Convention::VectorOperator)"
try FieldFrame $e "(self.equinoxes()[0] + dd_psi)" "self.equinoxes()[0]"
try FieldFrame $e "+ (self.projected() + complement)" "+ self.projected() + complement"
try FieldFrame $e "self.ut1_tai()) + self.projected() + complement }" "self.ut1_tai()) + (self.projected() + complement) }"
try FieldFrame $e "self.projected() + self.equinoxes()[1]" "self.projected()"
try FieldFrame $e "s - x * y * 0.5" "s - x * y"
try FieldFrame $e "let (x, y) = (x + dx, y + dy);" "let (x, y) = (x + dx, y);"
try FieldFrame $e "(-(r2 - 1.0)).sqrt() + 1.0" "r2 * -0.5 + 2.0"
try FieldFrame $e "((s + y.atan2(x)) * 0.5).sin_cos()" "((s + (y / x).atan()) * 0.5).sin_cos()"
try FieldFrame $e "[z * (xc + ys), -(r * (yc + xs)), r * (xc - ys), z * (yc - xs)]" "[z * xc + z * ys, -(r * (yc + xs)), r * (xc - ys), z * (yc - xs)]"
try FieldFrame $e "eop.length_of_day(date) * (-1.0 / JULIAN_DAY) + 1.0" "-(eop.length_of_day(date) / JULIAN_DAY) + 1.0000000000000002"
try FieldFrame $e "(eop.length_of_day(date) / JULIAN_DAY - 1.0) * -RATE" "T::from(RATE)"
try FieldFrame $e "[(Vector3::PLUS_I, y), (Vector3::PLUS_J, x), (Vector3::PLUS_K, tc * -S_PRIME_RATE)]" "[(Vector3::PLUS_I, y), (Vector3::PLUS_J, x), (Vector3::PLUS_K, T::ZERO)]"
try FieldFrame $e "(Vector3::PLUS_I, y), (Vector3::PLUS_J, x)" "(Vector3::PLUS_J, x), (Vector3::PLUS_I, y)"
try FieldFrame $e "self.earth.utc.offset_from_tai(date.date).to_f64() + 0.0)) / JULIAN_DAY" "0.0)) / JULIAN_DAY"
try FieldFrame $e "1.746647708617871).remainder_of(TWO_PI)" "1.746647708617871)"
try FieldFrame $e "part * TWO_PI" "days * TWO_PI"
try FieldFrame $e "Triple([rate * 0.0, rate * 0.0, rate * 1.0])" "Triple([T::ZERO, T::ZERO, rate])"
try FieldFrame $e "FieldEpoch::from(self.date.date).shifted_by(shift)" "FieldEpoch { date: self.date.date, shift }"
try FieldFrame $e "if of_data == version { raw }" "if true { raw }"
try FieldFrame $e "translation: h.moving(dt).position_shifted_by(dt)" "translation: h.moving(dt).position"
try FieldFrame $e "Self::from(h.moving(dt).shifted_by(dt)).then(&FieldTurn::uniform(h.turned(dt), Triple::fixed(h.rate)).into())" "Self::from(FieldTurn::uniform(h.turned(dt), Triple::fixed(h.rate))).then(&h.moving(dt).shifted_by(dt).into())"
try FieldFrame $e "rotation, rate: whole(bent.rate), acceleration: whole(bent.acceleration)" "rotation, rate: whole(bent.rate), acceleration: Triple::ZERO"
try FieldFrame $e "FieldTurn::uniform(rotation, whole(moving.rate))" "FieldTurn::still(rotation)"
try FieldFrame $e "Triple::sum_fixed([T::ONE, dt], [self.angles, self.rate])" "Triple::fixed(self.angles) + Triple::fixed(self.rate).by(dt)"
try FieldFrame $e "if angle.value() < f64::MIN_POSITIVE { return FieldRotation::IDENTITY; }" "if angle.value() < 1e-11 { return FieldRotation::IDENTITY; }"
t=src/frames/tree/field.rs
try FieldFrame $t "if date.has_zero_field() {" "if false {"
try FieldFrame $t "L::cut(FieldTurn::still(i.teme()).into())" "L::cut(FieldTurn::still(i.teme().revert()).into())"
CASES="60 trees,tables"
try FieldFrame $t "L::given(provider, self, date).map(Box::new)" "provider.full(self, date).map(L::cut).map(Box::new)"
try FieldFrame $t "Way::Fixed(change) => boxed(|| L::cut(FieldTransform::fixed(change)))" "Way::Fixed(change) => boxed(|| L::cut(FieldTransform::fixed(change).freeze()))"
try FieldFrame $t "-> Result<Box<Self>, Error> { table.at_rest(date, make) }" "-> Result<Box<Self>, Error> { table.at_rest(&date.date.into(), make) }"
try FieldFrame $t "or_insert_with(|| Rc::new(RefCell::new(new())))" "insert_entry(Rc::new(RefCell::new(new()))).into_mut()"
i=src/frames/interpolated/field.rs
try FieldFrame $i "self.kept.neighbors(date.date, " "self.kept.neighbors(date.shifted(1e-3).date, "
try FieldFrame $i ".collect::<Vec<_>>(), date, conditions)" ".collect::<Vec<_>>(), &date.date.into(), conditions)"
try FieldFrame $i 'kept: Kept::new(plain.kept.neighbors, plain.kept.grid) } }

    /// The change of frame at a date; `make` computes the exact one, with the date that it has then. 
    pub fn' 'kept: Kept::new(plain.kept.neighbors + 1, plain.kept.grid) } }

    /// The change of frame at a date; `make` computes the exact one, with the date that it has then. 
    pub fn'
try FieldFrame $i "if away(a.0) < away(b.0) { a } else { b }" "if away(a.0) <= away(b.0) { a } else { b }"
try FieldFrame $i "let away = |t: Epoch| date.since_epoch(t).value().abs();" "let away = |t: Epoch| date.since_epoch(t).value();"
try FieldFrame $i "interpolating.at(&t.into(), make)" "Some(make(t))"
try FieldFrame $i 'let (t, change) = kept.neighbors(date.date, &mut |t| (t, interpolating.at(&t.into(), make))).reduce(|a, b| if away(a.0) < away(b.0) { a } else { b }).expect("a table has neighbors");
        Ok((*t, apart(|| change.clone())?, date.since_epoch(*t)))' 'let (t, change) = kept.neighbors(date.date, &mut |t| (t, interpolating.at(&t.into(), make))).reduce(|a, b| if away(a.0) < away(b.0) { a } else { b }).expect("a table has neighbors");
        Ok((*t, apart(|| change.clone())?, T::from(date.since_epoch(*t).value())))'
unset CASES
# bodies, their frames and those of two bodies at dates with derivatives, frames on moving things, and frames that keep the changes to a peer
CASES="10 bodies"
b=src/bodies/field.rs
try FieldFrame $b "partition_point(|s| s.0 <= m.at.date)" "partition_point(|s| s.0 < m.at.date)"
try FieldFrame $b "(since * 2.0 - self.duration) / self.duration" "since * (2.0 / self.duration) - 1.0"
try FieldFrame $b "let twice = t + t;" "let twice = t * 2.0000000000000004;"
try FieldFrame $b "now[0] = twice * old[0] - older[0];" "now[0] = t * old[0] - (older[0] - t * old[0]);"
try FieldFrame $b "twice * old[j] + old[j - 1] * (2 * j) as f64 - older[j]" "twice * old[j] - older[j] + old[j - 1] * (2 * j) as f64"
try FieldFrame $b "let units = [1.0, scale, scale * scale];" "let units = [1.0, scale, scale * scale * 1.0000000000000002];"
try FieldFrame $b "Ok(raw.map(|u| u.times(k)))" "Ok(raw.map(|u| u.times(k.abs())))"
try FieldFrame $b "if given_in(center, frame, m) { return Ok(place); }" ""
try FieldFrame $b "if given_in(center, frame, m) { return Ok(position); }" ""
try FieldFrame $b "if given_in(center, frame, &m) { return Ok(velocity); }" "if given_in(center, frame, &m) { return Ok(velocity.times(1.0000000000000002)); }"
try FieldFrame $b "frame == above(center) && !m.date.has_zero_field()" "frame == above(center)"
try FieldFrame $b "if m.date.has_zero_field() {" "if false {"
try FieldFrame $b "(!p.iter().chain(&q).any(|x| x.value().is_nan())).then_some(known)" "Some(known)"
try FieldFrame $b "position_velocity(position, velocity).1" "position_velocity(position, velocity).1 + Triple::fixed(Vector3::PLUS_I).times(1e-9)"
try FieldFrame $b "TimeOffset { seconds: 10, attos: 0 }" "TimeOffset { seconds: 20, attos: 0 }"
try FieldFrame $b "(self.field_meridian(center, &later) - now) / 10.0" "(self.field_meridian(center, &later) - now) * 0.1"
try FieldFrame $b "Triple([rate * 0.0, rate * 0.0, rate * 1.0])" "Triple([T::ZERO, T::ZERO, rate])"
try FieldFrame $b "if center == Center::Earth { Triple::from_angles(node_of_earth(&time).0, T::ZERO) } else { node(pole) }" "node(pole)"
try FieldFrame $b "unit(Vector3::PLUS_K).cross(pole)" "pole.cross(unit(Vector3::PLUS_K))"
try FieldFrame $b "let [x, y, z] = direction(still.map(to_radians));" "let [x, y, z] = direction([still[0] + 360.0, still[1]].map(to_radians));"
try FieldFrame $b "FieldMoment { date: FieldEpoch::from(self.date.date).shifted_by(shift), at: self.at }" "FieldMoment { date: FieldEpoch { date: self.date.date, shift }, at: self.at }"
try FieldFrame $b "rate: whole(turning.rate), acceleration: whole(turning.acceleration) }.into())" "rate: whole(turning.rate), acceleration: Triple::ZERO }.into())"
try FieldFrame $b "rotation: e.field_equator(frame.center, m)?, rate: whole(turning.rate) })" "rotation: e.field_equator(frame.center, m)?, rate: Triple::ZERO })"
try FieldFrame $b "translation: -e.position_at(center, above(center), m)?, rotation" "translation: -e.state_at(center, above(center), m)?.position.times(1.0000000000000002), rotation"
try FieldFrame $b "rotation: e.field_equator(center, m)? }" "rotation: FieldRotation::fixed(e.field_equator(center, m)?.plain()) }"
try FieldFrame $b "e.field_libration(center, other, true, m)" "e.field_libration(center, other, false, m)"
try FieldFrame $b "cbrt(ratio / 3.0)" "(ratio / 3.0).cbrt() * 1.0000000001"
try FieldFrame $b "let square = (distance * distance).inverse();" "let square = distance.inverse() * distance.inverse();"
try FieldFrame $b "((r * r).inverse() + (d * d).inverse() * ratio) - (square" "((r * r).inverse() + (d * d).inverse() * ratio * 1.0000000000000002) - (square"
try FieldFrame $b "}, distance * (near + 1.0), distance * 2.0, 0.0)" "}, distance * (near + 1.0), distance * 2.0, 1.0)"
try FieldFrame $b "(d * d).inverse() * ratio + square - d * square * (1.0 + ratio) / distance)" "(d * d).inverse() * ratio + (square - d * square * (1.0 + ratio) / distance))"
try FieldFrame $b "}, distance * (1.0 - near), distance, 1.0)" "}, distance * (1.0 - near * 1.01), distance, 1.0)"
try FieldFrame $b "Some(r / distance)" "Some(r * distance.inverse())"
try FieldFrame $b "Vector3::new(0.0, 0.0, -1.0)]" "Vector3::PLUS_K]"
try FieldFrame $b "translation: -along(orbit.position.norm() * ratio), rotation" "translation: -along(orbit.position.times(ratio).norm()), rotation"
try FieldFrame $b "rate: whole(rate), acceleration: whole(acceleration) };" "rate: whole(turning_rate(turning)), acceleration: whole(acceleration) };
        fn turning_rate<T: Scalar>(q: FieldRotation<Derivative2<T>>) -> Triple<T> { FieldTurn::from(q).rate }"
try FieldFrame $b "position, velocity: whole(velocity), acceleration: whole(faster) }" "position, velocity: whole(velocity), acceleration: Triple::ZERO }"
CASES="1000 searches"
r=src/math/field_roots.rs
try FieldFrame $r "reach = growth * reach + step;" "reach = reach + step;"
try FieldFrame $r "let start = (min + max) * 0.5;" "let start = min + (max - min) * 0.25;"
try FieldFrame $r "if age_a >= 2 { -(b.1 / 16.0) }" "if age_a >= 2 { T::ZERO }"
try FieldFrame $r "if change - from >= to - change { from += 1; } else { to -= 1; }" "if change - from > to - change { from += 1; } else { to -= 1; }"
try FieldFrame $r "x[j] = (x[j] - x[j - 1]) / (y[j] - y[j - delta]);" "x[j] = (x[j] - x[j - 1]) / (y[j] - y[j - 1]);"
try FieldFrame $r "x[j] + v * (target - y[j])" "x[j] + (target - y[j]) * v * 1.0000000000000002"
try FieldFrame $r "< 0.0 { a.0 } else { b.0 }" "< 0.0 { b.0 } else { a.0 }"
try FieldFrame $r "    let width = accuracy.absolute + accuracy.relative * largest(a.0, b.0);
    loop {" "    loop {
    let width = accuracy.absolute + accuracy.relative * largest(a.0, b.0);"
try FieldFrame $r "(down - lower).value() <= 0.0 { lower }" "(down - lower).value() <= 0.0 { down }"
try FieldFrame $r "return Ok([near_b.0, b.0]);" "return Ok([start, b.0]);"
try FieldFrame $r "if change >= SIZE.div_ceil(2) {" "if change > SIZE.div_ceil(2) {"
try FieldFrame $r "if points > 2 && to - from != points {" "if points > 3 && to - from != points {"
CASES="10 poles"
try FieldFrame $b "self.pole_of(center).map_or_else(|| pole_and_node(center, m), |p| Ok(p.field_vectors(m)))?" "pole_and_node(center, m)?"
try FieldFrame $b "|p| p.meridian.at(&time).0)" "|p| p.north[0].at(&time).0)"
q=src/math/field_rotation.rs
try FieldFrame $q "> 1.0e-30) {" "> 1.0e-3) {"
try FieldFrame $q "if v.value() < -SAFE { -across() }" "if v.value() < -SAFE { v.asin() }"
try FieldFrame $q "else if v.value() > SAFE { across() }" "else if v.value() > SAFE { v.asin() }"
try FieldFrame $q "[s.atan2(z), angle * 1.0, (column[1] * -1.0).atan2(column[0])]" "[s.atan2(z), angle * 1.0, (column[0] / column[1]).atan()]"
CASES="24 moving"
try FieldFrame $t "tree.transform_boxed::<FieldTransform<T>>(self.from, self.to, date).map(|t| boxed(|| t.apply_fixed([Vector3::ZERO; 3])))" "tree.transform_boxed::<FieldTransform<T>>(self.to, self.from, date).map(|t| boxed(|| -t.place))"
try FieldFrame $t "tree.transform_boxed::<FieldStaticTransform<T>>(self.from, self.to, date).map(|t| apart(|| t.position_fixed(Vector3::ZERO)))" "tree.transform_boxed::<FieldStaticTransform<T>>(self.to, self.from, date).map(|t| apart(|| -t.translation))"
try FieldFrame $t "seen.position(tree, date).map(|position| boxed(" "seen.place(tree, date).map(|place| place.position).map(|position| boxed("
try FieldFrame $t "FieldOrbit::fixed(orbit, start)" "FieldOrbit::fixed(orbit, start.shifted(1e-3))"
try FieldFrame $t "Self { rotation: self.rotation, rate: self.rate, ..Self::IDENTITY }" "Self { rotation: self.rotation, rate: self.rate.times(1.0000000000000002), ..Self::IDENTITY }"
try FieldFrame $t "fn turned_only(&self) -> Self { self.turn.into() }" "fn turned_only(&self) -> Self { self.turn.revert().revert().into() }"
try FieldFrame $t "boxed(|| FieldMoment::new(*date))" "boxed(|| FieldMoment::new(date.shifted(1.0)))"
try FieldFrame $b "-place.position.times(self.mass_ratio(primary, secondary))" "-place.position.times(self.mass_ratio(secondary, primary))"
# seen only where a frame is not defined and one after it has samples
CASES="300 moving"
try FieldFrame src/frames/transform.rs "let above = step(frame)?;" "let above = step(frame).inspect_err(|_| if let Some(next) = parent(frame).filter(|&f| f != common) { let _ = step(next); })?;"
try FieldFrame src/frames/tree.rs "if change.is_undefined() {" "if false {"
try FieldFrame src/frames/tree/moving.rs "if motion.iter().all(|v| v.x.is_nan()) { motion } else {" "{"
CASES="100 missing"
try FieldFrame src/frames/tree/moving.rs "if position.x.is_nan() { position } else {" "{"
CASES="24 peers"
try FieldFrame $t "if let Some(change) = self.to_peer(from, to, date) { return change; }" ""
try FieldFrame $t "|frame| self.step_at::<FieldTransform<T>>(frame, &at).map(|t| boxed(|| L::cut(*t))))?;" "|frame| self.step_at(frame, &at))?;"
try FieldFrame $t "let key = (date.date, format!(\"{:?}\", date.shift.addendum()));" "let key = (date.date, String::new());"
CASES="40 old"
try FieldFrame $e "let sin2 = T::combine([sin1, cos1], [cos1, sin1]);" "let sin2 = (node * 2.0).sin();"
try FieldFrame $e "((f - d + node) * 2.0).sin_cos()" "((f + node - d) * 2.0).sin_cos()"
try FieldFrame $e "t2 * (cos1 * s(0.00006) + sin1 * s(0.00204) + cos_fd * s(0.00016))" "t2 * (cos1 * s(0.00006) - sin1 * s(0.00204) + cos_fd * s(0.00016))"
try FieldFrame $e "((t * s(-0.07259) + sin1 * s(0.00074) + sin_fd * s(0.00006)) * t + s(0.00385)) * t" "(t * s(-0.07259) + sin1 * s(0.00074) + sin_fd * s(0.00006)) * (t * t) + t * s(0.00385)"
# places and orbits in other frames
CASES="20 states"
q=src/frames/tree/field_states.rs
try FieldFrame $q "from == to && (!date.has_zero_field() || self.plain().peer(from) == Some(to))" "from == to"
try FieldFrame $q "self.transform_boxed::<FieldStaticTransform<T>>(from, to, date).map(|t| apart(|| t.position(p)))" "self.transform_boxed::<FieldKinematicTransform<T>>(from, to, date).map(|t| apart(|| t.at_rest().position(p)))"
try FieldFrame $q "apart(|| t.apply(place))" "apart(|| t.apply_fixed(place.plain()))"
try FieldFrame $q "if from == to || self.leaves(from, to, &stamped.at)" "if self.leaves(from, to, &stamped.at)"
try FieldFrame $q "(from, to, &stamped.at)?;" "(from, to, &stamped.at.date.into())?;"
try FieldFrame $q "self.moved(boxed(|| place.place_at(date)), place.frame, to)" "self.moved(boxed(|| place.stamped), place.frame, to)"
try FieldFrame $q "else { self.position(place.frame, to, date, position) }" "else { self.position(place.frame, to, &place.stamped.at, position) }"
try FieldFrame $q "boxed_ok(|| orbit.place_at(date))" "boxed_ok(|| orbit.stamped())"
try FieldFrame $q "apart(|| orbit.ahead_at(date))" "apart(|| orbit.place_at(date).map(|s| s.place.position))"
try FieldFrame $q "[from, to].into_iter().find(" "[from].into_iter().find("
try FieldFrame $q "if !orbit.forced {" "if false {"
try FieldFrame $q "FieldPlace::new(p, v)" "FieldPlace { position: p, velocity: v, acceleration: place.acceleration }"
o=src/orbits/field.rs
try FieldFrame $o "Some(kind) if orbit.variables.angle() != Some(kind) => orbit.with_angle(kind), _ => Ok(orbit)" "_ => Ok(orbit)"
# rates that are rounded differently in both
CASES="300 states"
try FieldFrame $q "self.transform_boxed::<FieldKinematicTransform<T>>(from, to, date).map(|t| apart(|| t.position_velocity(p, v)))" "self.transform_boxed::<FieldTransform<T>>(from, to, date).map(|t| apart(|| t.kinematic().position_velocity(p, v)))"
try FieldFrame $q "let place = orbit.place()?;
        if from == to { return Ok(place.velocity); }
        Ok(self.position_velocity(from, to, &orbit.at, place.position, place.velocity)?.1)" "let place = orbit.place()?;
        if from == to { return Ok(place.velocity); }
        Ok(self.state(from, to, &orbit.at, place)?.velocity)"
# bodies that turn by a formula of the user
CASES="20 formulas"
try FieldFrame $b "if let Some(turns) = self.formula_of(center) { return turns.equator(&m.date); }" ""
try FieldFrame $b "if let Some(turns) = self.formula_of(center) { return turns.meridian(&m.date); }" ""
try FieldFrame $b "&& !self.is_by_formula(frame, m.at)" ""
try FieldFrame src/frames/tree.rs "undefined.set(!self.is_by_formula::<T>(f, date));" "undefined.set(true);"
try FieldFrame src/bodies/formula.rs "BodyAxes::Equator => unturned()," "BodyAxes::Equator => true,"
unset CASES
try FieldOrbit $o "self.ahead_at(at).map(|p| if at.has_zero_field() { unturned(p) } else { p })" "self.ahead_at(at)"
unset CASES
# local orbital frames, ellipsoids and stations with derivatives
l=src/lof/field.rs
CASES="200 axes"
try FieldGround $l "&& !(signed && x.value().is_sign_negative())" ""
try FieldGround $l "self.rotation_at(place, x.is_zero() && y.is_zero())" "self.rotation_at(place, x.value() == 0.0 && y.value() == 0.0)"
try FieldGround $l "Axes::Tnw => (v, m, [Vector3::PLUS_I, Vector3::PLUS_K])" "Axes::Tnw => (v, m.cross(v), [Vector3::PLUS_I, Vector3::PLUS_J])"
try FieldGround $l "Axes::LvlhCcsds | Axes::Vvlh => (p, m, [MINUS_K, MINUS_J])" "Axes::LvlhCcsds | Axes::Vvlh => (m, p, [MINUS_J, MINUS_K])"
try FieldGround $l "Axes::Eqw => (Triple([-m.0[1], m.0[0], T::ZERO]), m, [Vector3::PLUS_I, Vector3::PLUS_K])" "Axes::Eqw => (m, Triple([-m.0[1], m.0[0], T::ZERO]), [Vector3::PLUS_K, Vector3::PLUS_I])"
try FieldGround $l "Axes::Ned => (p, east(p, above_pole), [MINUS_K, Vector3::PLUS_J])" "Axes::Ned => (east(p, above_pole), p, [Vector3::PLUS_J, MINUS_K])"
try FieldGround $l "rotation.apply(place.momentum()).scale(place.position.norm_sq().inverse())" "rotation.apply(place.momentum().scale(place.position.norm_sq().inverse()))"
try FieldGround $l "if self.inertial { return Ok(" "if false { return Ok("
try FieldGround $l "place: FieldPlace::new(-place.position, Triple::ZERO)" "place: -*place"
try FieldGround $l "Ok(FieldTransform::from(-*place).then(&turn.into()))" "Ok(FieldTransform { place: turn.apply(-*place), turn })"
try FieldGround $l "acceleration: whole(turn.acceleration)" "acceleration: Triple::fixed(whole::<T>(turn.acceleration).plain())"
try FieldGround $l "if self == other { return Ok(FieldRotation::IDENTITY); }" ""
try FieldGround $l "if self == other { return Ok(FieldTransform::IDENTITY); }" ""
try FieldGround $l "self.field_rotation(place)?.revert().compose(other.field_rotation(place)?, Convention::FrameTransform)" "self.field_rotation(place)?.compose(other.field_rotation(place)?.revert(), Convention::FrameTransform).revert()"
# few satellites are above a pole
CASES="2000 axes"
try FieldGround $l "self.rotation_at(&moving, [position, velocity, acceleration].iter().all(|v| are_zero(&v.0[..2])))" "self.field_rotation(&moving)"
# places above an ellipsoid
g=src/ellipsoid/field.rs
CASES="300 shapes"
try FieldGround $g "if p.latitude.value() > FRAC_PI_2 {" "if false {"
try FieldGround $g "Triple([-(cl * s), -(sl * s), c])" "Triple([-cl * s, -sl * s, (T::ONE - s * s).sqrt()])"
try FieldGround $g "let n = (-(sp * sp * e2 - 1.0)).sqrt().inverse() * self.radius;" "let n = (-(sp * sp * e2 - 1.0)).sqrt().inverse() * self.radius * 1.0000000000000002;"
try FieldGround $g "let r = (n + p.altitude) * cp;" "let r = n * cp + p.altitude * cp;"
try FieldGround $g "if r.value() <= THRESHOLD * z.value().abs() {" "if r.value() <= 0.0 * z.value().abs() {"
try FieldGround $g "else if z.value().abs() <= THRESHOLD * r.value() {" "else if z.value().abs() <= 0.0 * r.value() {"
try FieldGround $g "-(r / dz.abs()).atan() + T::from(PI * 0.5)" "(dz.abs() / r).atan()"
try FieldGround $g "dz.hypot(r) - osculating)" "(dz * dz + r * r).sqrt() - osculating)"
try FieldGround $g "if dr.value() >= 0.0 {" "if dr.value() >= f64::NEG_INFINITY {"
try FieldGround $g "signed((-(close * close) + a2).sqrt() * g, z)" "signed((-(close * close) + a2).sqrt() * g, T::ONE)"
try FieldGround $g "let bn = csncn * 1.5 * ((r * sn - zc * cn) * an - csncn);" "let bn = (csncn * ((r * sn - zc * cn) * an - csncn)) * 1.5;"
try FieldGround $g "(sn, cn) = ((sn + old_sn) * 0.5, (cn + old_cn) * 0.5);" "(sn, cn) = (sn * 0.25 + old_sn * 0.75, cn * 0.25 + old_cn * 0.75);"
try FieldGround $g "(sn, cn) = (sn.scalb(-e), cn.scalb(-e));" ""
try FieldGround $g "(r * cc + abs_z * sn - an * (a * g)) / (an2 - cn2 * e2).sqrt()" "(r * cc + (abs_z * sn - an * (a * g))) / (an2 - cn2 * e2).sqrt()"
try FieldGround $g "< 1.0e-15 { break; }" "< 1.0e-9 { break; }"
try FieldGround $g "None => FieldLine::through(line.origin, line.at_fixed(1.0e6))" "None => Some(*line)"
try FieldGround $g "let b = -((x * dx + y * dy) * g2 + z * dz);" "let b = -(x * dx + y * dy) * g2 + z * -dz * 1.0000000000000002;"
try FieldGround $g "if b.value() < 0.0 { (b - s) / a } else { c / (b + s) }" "(b - s) / a"
try FieldGround $g "let second = c / (a * first);" "let second = c / a / first;"
try FieldGround $g "if (first.value() - wanted).abs() < (second.value() - wanted).abs() { first } else { second }" "if (first.value() - wanted).abs() > (second.value() - wanted).abs() { first } else { second }"
try FieldGround $g "z.atan2((x * x + y * y).sqrt() * self.ratios().2)" "(z / self.ratios().2).atan2((x * x + y * y).sqrt())"
try FieldGround $g "Triple::sum_of([1.0 - k, k], [from, to])" "(from + delta.times(k))"
try FieldGround $g "if climb(&first) >= 0.0 { return Ok(first); }" ""
try FieldGround $g "if climb(&last) <= 0.0 { return Ok(last); }" "if climb(&last) <= 0.0 { return Ok(first); }"
try FieldGround $g "signed(delta.sqrt(), line.abscissa(close))" "delta.sqrt()"
try FieldGround $g "if missing.value().abs() <= 1.0e-6 { return Ok(p); }" "if missing.value().abs() <= 1.0e-3 { return Ok(p); }"
try FieldGround $g "if latitude.value().abs() <= 1.0e-12 { return T::ZERO; }" ""
try FieldGround $g "(T::from(PI) / 4.0 + latitude / 2.0).tan().log()" "(latitude / 2.0 + T::from(PI) / 4.0 * 1.0000000000000002).tan().log()"
try FieldGround $g "normalize_angle(to.longitude - from.longitude, T::ZERO)" "(to.longitude - from.longitude)"
try FieldGround $g "if azimuth.value() < 0.0 { azimuth + T::from(PI) * T::from(2.0) } else { azimuth }" "azimuth"
# plane sections and the limb
try FieldGround $g "(x * x + y * y + z * z - 1.0).value() <= 0.0" "(x * x + y * y + z * z - 1.0).value() <= 1e-3"
try FieldGround $g "let u = normal.orthogonal();" "let u = -normal.orthogonal();"
try FieldGround $g "if d.value() >= 0.0 { d + root } else { d - root }" "(d + root)"
try FieldGround $g "let sin = tangent * cos;" "let sin = sin2.sqrt();"
try FieldGround $g "if (l - m).value() > 0.0 {" "if (l - m).value() >= 0.0 {"
try FieldGround $g "if x.value() <= THRESHOLD * y.value().abs() {" "if x.value() < 0.0 {"
try FieldGround $g "if y.value().abs() <= THRESHOLD * x.value() {" "if y.value().abs() < 0.0 {"
try FieldGround $g "let delta = T::combine([beta, -alpha], [beta, gamma]);" "let delta = beta * beta - alpha * gamma;"
try FieldGround $g "if beta.value() <= 0.0 { (delta.sqrt() - beta) / alpha } else { -gamma / (delta.sqrt() + beta) }" "(delta.sqrt() - beta) / alpha"
try FieldGround $g "let threshold = THRESHOLD * THRESHOLD * a2.value();" "let threshold = 1e-6 * THRESHOLD * a2.value();"
try FieldGround $g "[signed(px, p[0]), py]" "[px, py]"
try FieldGround $g "((rho - d) * z - rho * -across) / (d * d)" "((rho - d) * z + rho * -across) / (d * d)"
try FieldGround $g "[0, 1].map(|i| f[i] * e[i] * e[i] * e[i])" "[0, 1].map(|i| f[i] * (e[i] * e[i] * e[i]))"
try FieldGround $g "if self.field_is_inside(observer) { return Err(Orekit::PointInsideEllipsoid.into()); }" ""
try FieldGround $g "let tangents = if x.value() > 0.0 {" "let tangents = if x.value() > f64::NEG_INFINITY {"
try FieldGround $g "<= 0.0 { p } else { q }" "> 0.0 { p } else { q }"
# what stations see
k=src/ground/field.rs
try FieldGround $k "[p.east(), p.zenith()], [Vector3::PLUS_I, Vector3::PLUS_K]" "[p.zenith(), p.east()], [Vector3::PLUS_K, Vector3::PLUS_I]"
try FieldGround $k "translation: -self.field_position(p)" "translation: -Triple::fixed(self.field_position(p).plain())"
CASES="800 stations"
try FieldGround $k "if azimuth.value() < 0.0 { azimuth + TWO_PI } else { azimuth }" "azimuth"
try FieldGround $k "elevation: local.delta()" "elevation: local.0[2].atan2((local.0[0] * local.0[0] + local.0[1] * local.0[1]).sqrt())"
try FieldGround $k "Triple([self.range * ce * sa, self.range * ce * ca, self.range * se])" "Triple([self.range * (ce * sa), self.range * (ce * ca), self.range * se])"
try FieldGround $k "Ok(p.dot(v) / p.norm())" "Ok(p.unit().map_or(T::ZERO, |u| u.dot(v)))"
try FieldGround $k "self.position_velocity(from, station, date, place.position, place.velocity)?" "self.position_velocity(from, station, &date.date.into(), place.position, place.velocity)?"
unset CASES
m=src/collision/field.rs
try FieldCollision src/collision.rs "if !(0.0..=1.0).contains(&v) && !v.is_nan()" "if !(0.0..=1.01).contains(&v) && !v.is_nan()"
try FieldCollision $m "if self.count > self.max - 1 { return Err(Error::new(Hipparchus::MaxCountExceeded, [self.max.into()])); }" "if self.count > self.max { return Err(Error::new(Hipparchus::MaxCountExceeded, [self.max.into()])); }"
try FieldCollision $m "if self.min_iterations == 1 {" "if false {"
try FieldCollision $m "let s = (t * 4.0 - oldt) / 3.0;" "let s = (t * 3.0 - oldt) / 2.0;"
try FieldCollision $m "let t = (oldt + sum * spacing) * 0.5;" "let t = (oldt + sum * spacing) * 0.6;"
try FieldCollision $m "let r = ((1i64 << (2 * j)) - 1) as f64;" "let r = ((1i64 << (2 * j)) + 1) as f64;"
try FieldCollision $m "*s = (*s + sum * spacing) * 0.5;" "*s = (*s + sum * spacing) * 0.49;"
try FieldCollision $m "let u = radius.powi(2) / (sigma_x * sigma_y);" "let u = radius.square() / (sigma_x * sigma_y);"
try FieldCollision $m "if ur <= 0.01 || vr <= 1.0 {" "if ur <= 0.01 || vr <= 2.0 {"
try FieldCollision $m "let value = (d2 * -0.5).exp() * self.radius.square() / (det.sqrt() * 2.0);" "let value = (d2 * -0.5).exp() * self.radius.square() / (det.sqrt() * 2.1);"
try FieldCollision $m "let value = (self.radius * self.radius) / (d2 * det.sqrt() * E);" "let value = (self.radius * self.radius) / (d2 * det.sqrt() * 2.7);"
try FieldCollision $m "return FieldProbability::checked((u0 + l0) * 0.5, u0, l0);" "return FieldProbability::checked((u0 + l0) * 0.5, l0, u0);"
try FieldCollision $m "let value = sum * (rescaling_counter * fast::log(10.0) - p_r_sq).exp();" "let value = sum * (-p_r_sq).exp();"
try FieldCollision $m "const UPPER_LIMIT: i32 = 10_000;" "const UPPER_LIMIT: i32 = 100_000;"
try FieldCollision $m "(r_sq_over_two_sigma_sq * (-1.0 / 720.0) + 1.0 / 24.0)" "(r_sq_over_two_sigma_sq * (-1.0 / 120.0) + 1.0 / 24.0)"
try FieldCollision src/math/special.rs "if x.value() >= (a + 1.0).value() {" "if x.value() >= (a + 2.0).value() {"
try FieldCollision src/math/field_lu.rs "for i in 0..N { d = d * self.factors[i][i]; }" "for i in 0..N - 1 { d = d * self.factors[i][i]; }"
try FieldCollision src/math/fast.rs "let xpa = 1.0 + x;" "let xpa = 1.0001 + x;"
try FieldCollision $m "Self::Romberg => 32," "Self::Romberg => 33,"
try FieldCollision $m "delta <= rlimit || delta <= self.absolute_accuracy" "delta <= rlimit"
try FieldCollision $m "delta <= rlimit || delta <= self.absolute_accuracy" "delta <= self.absolute_accuracy"
try FieldCollision $m "let t = trapezoid_stage(&mut s, &mut eval, lower, upper, i)?;
                    if i >= self.min_iterations" "let t = trapezoid_stage(&mut s, &mut eval, lower, upper, i)?;
                    if i > self.min_iterations"
try FieldCollision $m "if iters.count >= self.min_iterations && converged(olds, s)" "if iters.count > self.min_iterations && converged(olds, s)"
try FieldCollision $m "let t = (oldt + sum * spacing) * 0.5;
                    if i >= self.min_iterations" "let t = (oldt + sum * spacing) * 0.5;
                    if i > self.min_iterations"
try FieldCollision $m "if i >= self.min_iterations && converged(olds, s)" "if i > self.min_iterations && converged(olds, s)"
try FieldCollision $m "iters.increment()?;
                    for j in" "if i < self.max_iterations { iters.increment()?; }
                    for j in"
try FieldCollision $m "if ur <= 0.01 || vr <= 1.0 {" "if ur <= 0.02 || vr <= 1.0 {"
try FieldCollision $m "ur > 0.01 && ur <= 1.0 ||" "ur > 0.01 && ur <= 1.5 ||"
try FieldCollision $m "vr > 1.0 && vr <= 9.0" "vr > 1.0 && vr <= 8.0"
try FieldCollision $m "ur > 1.0 && ur <= 25.0 ||" "ur > 1.0 && ur <= 35.0 ||"
try FieldCollision $m "vr > 9.0 && vr <= 25.0" "vr > 9.0 && vr <= 20.0"
try FieldCollision $m "if u0_temp.value() > 1.0 { T::ONE } else { u0_temp }" "u0_temp"
try FieldCollision $m "if u0.value() - l0.value() <= accuracy {" "if u0.value() - l0.value() <= 0.5 * accuracy {"
try FieldCollision $m "n1.max(n2).wrapping_sub(1)" "n1.wrapping_sub(1)"
try FieldCollision $m "n1.max(n2).wrapping_sub(1)" "n2.wrapping_sub(1)"
try FieldCollision $m "n1.max(n2).wrapping_sub(1)" "n1.max(n2)"
try FieldCollision $m ".min(max_terms)" ""
try FieldCollision $m "n_max.clamp(0, 4)" "n_max.clamp(1, 4)"
try FieldCollision $m "for &term in &initial[..init_limit] {
            sum = sum + term;
            if sum.value() > LAAS_SCALING_THRESHOLD {" "for &term in &initial[..init_limit] {
            sum = sum + term;
            if false {"
try FieldCollision $m "for _ in 0..n_max - 4 {
            if sum.value() > LAAS_SCALING_THRESHOLD {" "for _ in 0..n_max - 4 {
            if false {"
try FieldCollision $m "const LOWER_LIMIT: i32 = 10;" "const LOWER_LIMIT: i32 = 12;"
try FieldCollision $m "fast::min(sigma_x, (xm * xm + ym * ym).sqrt())" "sigma_x"
try FieldCollision $m "erf((radius - ym) / root_two_sy)?" "erf((radius - ym) / sigma_y)?"
try FieldCollision $m "if miss_distance > radius_real + PATERA_EQUALITY_THRESHOLD {" "if miss_distance > radius_real + 0.05 {"
try FieldCollision $m "if miss_distance < radius_real - PATERA_EQUALITY_THRESHOLD {" "if miss_distance < radius_real - 0.05 {"
m=src/math/special.rs
try FieldCollision $m "if x.value().abs() > 40.0 {" "if false {"
try FieldCollision $m "if x.value() > 0.0 { T::ONE } else { -T::ONE }" "T::ONE"
try FieldCollision $m "Some(if x.value() < 0.0 { -ret } else { ret })" "Some(ret)"
try FieldCollision $m "        return Some(T::ZERO);
    }
    if x.value() >= (a" "    }
    if x.value() >= (a"
try FieldCollision $m "an = an * (x / (a + n));" "an = an * x / (a + n);"
try FieldCollision $m "while Real::abs(an / sum).value() > epsilon" "while Real::abs(an / sum).value() > 1e-13"
try FieldCollision $m "if Real::abs(delta_n - 1.0).value() < epsilon {" "if Real::abs(delta_n - 1.0).value() < 1e-13 {"
m=src/math/fast.rs
try Math $m "if x == -1.0 { return f64::NEG_INFINITY; }" "if x == -1.0 { return f64::NAN; }"
try Math $m "if x == f64::INFINITY { return f64::INFINITY; }
    if x > 1e-6" "if x > 1e-6"
try Math $m "if x > 1e-6 || x < -1e-6 {" "if x > 1e-5 || x < -1e-6 {"
try Math $m "if x > 1e-6 || x < -1e-6 {" "if x > 1e-6 || x < -1e-5 {"
try Math $m "if xpa < 0.0 || xpa.is_nan() { return f64::NAN; }" ""
try Math $m "let y = (x * (1.0 / 3.0) - 0.5) * x + 1.0;" "let y = 1.0 - 0.5 * x;"
try FieldTime src/math/scalar.rs "1.0 / (1.0 + self.v)" "1.0 / (1.0 - self.v)"
try FieldTime src/math/scalar.rs "self.compose(self.v.log1p(), (self.v + 1.0).inverse())" "self.compose(self.v.log1p(), self.v.inverse())"
try FieldTime src/math/scalar.rs "fn log1p(self) -> Self { let i = (self.v + 1.0).inverse(); self.compose([self.v.log1p(), i, -(i * i)]) }" "fn log1p(self) -> Self { let i = (self.v + 1.0).inverse(); self.compose([self.v.log1p(), i, i * i]) }"
m=src/lof/field.rs
try FieldEncounter $m "if above_pole {" "if false {"
m=src/collision/field/encounter.rs
try FieldEncounter $m "let y_axis = z_axis.cross(self.other.position - origin.position);" "let y_axis = (self.other.position - origin.position).cross(z_axis);"
try FieldEncounter $m "let x_axis = origin.velocity.cross(self.other.velocity).unit()?;" "let x_axis = self.other.velocity.cross(origin.velocity).unit()?;"
try FieldEncounter $m "Plane::Valsecchi => [[T::ONE, T::ZERO, T::ZERO], [T::ZERO, T::ZERO, T::ONE]]," "Plane::Valsecchi => [[T::ONE, T::ZERO, T::ZERO], [T::ZERO, T::ONE, T::ZERO]],"
try FieldEncounter $m "let d_o_d_i = mat_mul(&d_o_d_c, &d_c_d_i);" "let d_o_d_i = mat_mul(&d_c_d_i, &d_o_d_c);"
try FieldEncounter $m "FieldCovarianceFrame::Inertial(_) => Ok(*self)," "FieldCovarianceFrame::Inertial(_) => self.change_type(orbit, Variables::Cartesian),"
try FieldEncounter $m "if !reference.at.is_close_to(&other.at, tca_tolerance) {" "if false {"
try FieldEncounter $m "let eig_x = (sx2 + sy2) * 0.5 - recurrent;" "let eig_x = (sx2 + sy2) * 0.5 + recurrent;"
try FieldEncounter $m "else if (sx2 - sy2).value() > 0.0 {" "else if false {"
try FieldEncounter $m "(recurrent - correlation.sign() * (recurrent.powi(2) + 1.0).sqrt()).atan()" "(recurrent + correlation.sign() * (recurrent.powi(2) + 1.0).sqrt()).atan()"
try FieldEncounter $m "let other_in_ref = same_frame_position(self.other.position()?, self.other.at.has_zero_field());" "let other_in_ref = same_frame_position(self.other.place()?.position, self.other.at.has_zero_field());"
try FieldEncounter $m "let alpha_c = T::from(5.864);" "let alpha_c = T::from(5.865);"
try FieldEncounter $m "let sigma_v = (sigma_sq_normal - mat_t_mul(&b, &off_plane)[0][0]).sqrt();" "let sigma_v = sigma_sq_normal.sqrt();"
try FieldEncounter $m "if !self.reference.at.is_close_to(&self.other.at, DEFAULT_TCA_TOLERANCE) {" "if false {"
# encounters and relative motion with derivatives: the same frame at dates with and without derivatives, and zeros with a sign (more on the frames is in FieldTransform and FieldGround)
m=src/collision/field/frames.rs
try FieldEncounter $m "if plain_date { FieldStaticTransform::IDENTITY.position(p) } else { p }" "FieldStaticTransform::IDENTITY.position(p)"
try FieldEncounter $m "if plain_date { FieldKinematicTransform" "if true { FieldKinematicTransform"
try FieldEncounter $m "if plain_date { FieldKinematicTransform" "if false { FieldKinematicTransform"
try FieldRelativeMotion $m "if plain_date { FieldTransform::IDENTITY.apply(place) } else { place }" "FieldTransform::IDENTITY.apply(place)"
try FieldRelativeMotion $m "if plain_date { FieldTransform::IDENTITY.apply(place) } else { place }" "place"
try FieldRelativeManeuver $m "if self == other { Ok(place) } else { Ok(self.field_transform_to(other, center)?.apply(place)) }" "Ok(self.field_transform_to(other, center)?.apply(place))"
m=src/lof/field.rs
try FieldEncounter $m "if are_zero(&place.acceleration.0) {" "if false {"
try FieldEncounter $m "if are_zero(&place.acceleration.0) {" "if place.acceleration.0.iter().all(|c| c.value() == 0.0) {"
try FieldEncounter $m "if are_zero(&place.acceleration.0) {" "if place.acceleration.0.iter().all(|c| c.is_zero()) {"
try FieldEncounter $m "[position, velocity, acceleration].iter().all(|v| are_zero(&v.0[..2]))" "[position, velocity, acceleration].iter().all(|v| v.0[..2].iter().all(|c| c.is_zero()))"
try FieldEncounter $m "[position, velocity, acceleration].iter().all(|v| are_zero(&v.0[..2]))" "[position].iter().all(|v| are_zero(&v.0[..2]))"
m=src/collision/field/encounter.rs
try FieldEncounter $m "if in_vars == target {" "if false {"
try FieldEncounter $m "                if lof_in == lof_out {
                    return Ok(*self);
                }" ""
try FieldEncounter $m "let d_o_d_c = orbit.convert(target)?.jacobian(out_angle)?;" "let d_o_d_c = orbit.convert(target)?.jacobian(in_angle)?;"
try FieldEncounter $m "jacobian_by_elements(in_angle)" "jacobian_by_elements(out_angle)"
try FieldEncounter $m "let tca = reference.at;" "let tca = other.at;"
try FieldEncounter $m "other_covariance, reference_radius + other_radius" "other_covariance, other_radius + other_radius"
try FieldEncounter $m "let recurrent = (((sx2 - sy2) * 0.5).powi(2) + cross.square()).sqrt();" "let recurrent = (((sx2 - sy2) * 0.5).square() + cross.square()).sqrt();"
try FieldEncounter $m "Real::abs(cross).value() > zero_threshold" "cross.value() > zero_threshold"
try FieldEncounter $m "Real::abs(cross).value() > zero_threshold" "Real::abs(cross).value() >= zero_threshold"
try FieldEncounter $m "T::from(FRAC_PI_2)" "T::ZERO"
try FieldEncounter $m "(recurrent.powi(2) + 1.0)" "(recurrent.square() + 1.0)"
try FieldEncounter $m "let inv = FieldLu::new(diag).ok_or(Hipparchus::SingularMatrix)?.inverse();" "let inv = [[diag[0][0].inverse(), T::ZERO], [T::ZERO, diag[1][1].inverse()]];"
try FieldEncounter $m "((recurrent + 1.0).sqrt() + recurrent.sqrt())" "(recurrent + 1.0).sqrt()"
try FieldEncounter $m "sigma_x: diag[0][0].sqrt(), sigma_y: diag[1][1].sqrt()" "sigma_x: diag[1][1].sqrt(), sigma_y: diag[0][0].sqrt()"
try FieldEncounter $m "Plane::Default => Triple::fixed(Vector3::PLUS_K)" "Plane::Default => Triple::fixed(Vector3::PLUS_J)"
try FieldEncounter $m "FieldCovarianceFrame::Inertial(_) => c2," "FieldCovarianceFrame::Inertial(v) => convert_at(&c2, other, Representation::Inertial(v), CARTESIAN)?,"
try FieldEncounter $m "plain_turn(&reference, &other)" "Some(plain_turn(&reference, &other)?)"
try FieldEncounter $m "FieldCovarianceFrame::Encounter(e) => plain_transform_covariance(&e.plain_transform(reference)?.inverse().then(&place.transform(TNW, reference.mu)?).jacobian(), &c1)," "FieldCovarianceFrame::Encounter(_) => return None,"
try FieldEncounter $m "FieldCovarianceFrame::Encounter(e) => plain_transform_covariance(&e.plain_transform(other)?.inverse().jacobian(), &c2)," "FieldCovarianceFrame::Encounter(_) => return None,"
try FieldEncounter $m "Rotation::aligning([unit(speed.cross(velocity))?, along], [Vector3::PLUS_I, Vector3::PLUS_J])" "Rotation::aligning([unit(velocity.cross(speed))?, along], [Vector3::PLUS_I, Vector3::PLUS_J])"
# the frame in which a covariance is already
try FieldEncounter $m "FieldCovarianceFrame::Encounter(_) if same =>" "FieldCovarianceFrame::Encounter(_) if false =>"
try FieldEncounter $m "FieldCovarianceFrame::Encounter(_) if same =>" "FieldCovarianceFrame::Encounter(e) if e == enc_out =>"
try FieldEncounter $m "make_orbit(1)" "make_orbit(0)"
try FieldEncounter $m "p.velocity.z], attractions[i])?;" "p.velocity.z], attractions[0])?;"
try FieldEncounter $m "p.velocity.z], attractions[i])?;" "p.velocity.z], 3.986004418e14)?;"
try FieldEncounter $m "fixed_lof(&conj.covariances[1]" "fixed_lof(&conj.covariances[0]"
unset CASES
m=src/relative/field.rs
try FieldRelativeMotion $m "let a = if qrt[minor][minor].value() > 0.0 {" "let a = if qrt[minor][minor].value() < 0.0 {"
try FieldRelativeMotion $m "alpha = alpha / denom;" "alpha = -alpha / denom;"
try FieldRelativeMotion $m "if d.value().abs() <= 0.0 {" "if d.value().abs() < 0.0 {"
try FieldRelativeMotion $m "y[row][k] = y[row][k] + alpha[k] * d;" "y[row][k] = y[row][k] - alpha[k] * d;"
try FieldRelativeMotion $m "y[i][k] = y[i][k] - y[j][k] * r_ij;" "y[i][k] = y[i][k] + y[j][k] * r_ij;"
try FieldRelativeMotion $m "let field_shift = date.since(&target.at) - time_offset.to_f64();" "let field_shift = T::ZERO;"
try FieldRelativeMotion $m "[cos_nt * -3.0 + 4.0, T::ZERO, T::ZERO]," "[cos_nt * -3.0 + 4.1, T::ZERO, T::ZERO],"
try FieldRelativeMotion $m "[(cos_nt - 1.0) * 2.0 / mean_motion, (sin_nt * 4.0 - nt * 3.0) / mean_motion, T::ZERO]," "[(cos_nt - 1.0) * 2.0 / mean_motion, (sin_nt * 4.0 - nt * 2.9) / mean_motion, T::ZERO],"
try FieldRelativeMotion $m "[T::ZERO, T::ZERO, -(sin_nt * mean_motion)]," "[T::ZERO, T::ZERO, sin_nt * mean_motion],"
try FieldRelativeMotion $m "[sin_nt * -2.0, cos_nt * 4.0 - 3.0, T::ZERO]," "[sin_nt * -2.0, cos_nt * 4.0 - 3.1, T::ZERO],"
try FieldRelativeMotion $m "let sub = mat_sub(&pf, &mat_mul(&cw.phi_rr, &p0));" "let sub = mat_add(&pf, &mat_mul(&cw.phi_rr, &p0));"
try FieldRelativeMotion $m "[T::ZERO + 1.0, c * -1.0 + (c * -1.0) / rho, s + s / rho, rho.powi(2) * j * 3.0]," "[T::ZERO + 1.0, c * -1.0 + (c * -1.0) / rho, s + s / rho, rho.powi(2) * j * 2.9],"
try FieldRelativeMotion $m "rho0 * 3.0 + e2 + -1.0," "rho0 * 3.0 + e2,"
try FieldRelativeMotion $m "[(s_delta / rho_delta) * -1.0, c_delta / rho_delta]," "[s_delta / rho_delta, c_delta / rho_delta],"
try FieldRelativeMotion $m "let k2_e_sin = k2 * eccentricity * sin_nu;" "let k2_e_sin = k2 * eccentricity * cos_nu;"
try FieldRelativeMotion $m "FieldElements { variables: Variables::Keplerian(Anomaly::True), values: [a, e, i, pa, raan, true_anomaly] }," "FieldElements { variables: Variables::Keplerian(Anomaly::True), values: [a, e, i, pa, raan, T::ZERO] },"
try FieldRelativeMotion $m "if sin_delta_nu.value() == 0.0 || det.value() == 0.0 {" "if false {"
try FieldRelativeMotion $m "let det = d23 * d14 - d24 * d13;" "let det = d23 * d14 + d24 * d13;"
try FieldRelativeMotion $m "let factor = (self.r_diag[minor] * self.qrt[minor][minor]).inverse();" "let factor = T::ONE / (self.r_diag[minor] * self.qrt[minor][minor]);"
try FieldRelativeMotion $m "if waypoints_lof == CW_LOF {" "if waypoints_lof.axes == CW_LOF.axes {"
try FieldRelativeMotion $m "if waypoints_lof == YA_LOF {" "if waypoints_lof.axes == YA_LOF.axes {"
try FieldRelativeMotion $m "[(sin_nt - nt) * 6.0, T::ONE, T::ZERO]," "[sin_nt * 6.0 - nt * 6.0, T::ONE, T::ZERO],"
try FieldRelativeMotion $m "let e2 = target_e.powi(2);" "let e2 = target_e * target_e;"
try FieldRelativeMotion $m "let rho_fn = |theta: T| target_e * Scalar::cos(theta) + 1.0;" "let rho_fn = |theta: T| T::combine([target_e, T::ONE], [Scalar::cos(theta), T::ONE]);"
try FieldRelativeMotion $m "e2 * -1.0 + 1.0," "(T::ONE - target_e) * (target_e + 1.0),"
try FieldRelativeMotion $m "c0 + c0 / rho0 + target_e," "c0 + target_e + c0 / rho0,"
try FieldRelativeMotion $m "rho0.powi(2) * -1.0," "rho0 * rho0 * -1.0,"
try FieldRelativeMotion $m "let a = target_state.get(Element::SemiMajorAxis)?;" "let a = self.target_orbit.get(Element::SemiMajorAxis)?;"
try FieldRelativeMotion $m "let mu = target_state.mu;" "let mu = self.target_orbit.mu;"
try FieldRelativeMotion $m "let a = final_kep.values[0];" "let a = initial_kep.values[0];"
try FieldRelativeMotion $m "let e = final_kep.values[1];" "let e = initial_kep.values[1];"
try FieldRelativeMotion $m "let transfer = mat_mul(&in_inv, &mat_mul(&ya.in_plane, &in_tr));" "let transfer = mat_mul(&mat_mul(&in_inv, &ya.in_plane), &in_tr);"
try FieldRelativeMotion $m "let vyf = mat_vec(&mat_mul(&mat_mul(&out_inv, &ya.out_plane), &out_tr), [y0, vy0])[1];" "let vyf = mat_vec(&mat_mul(&out_inv, &mat_mul(&ya.out_plane, &out_tr)), [y0, vy0])[1];"
try FieldRelativeMotion $m "let det = d23 * d14 - d24 * d13;" "let det = T::combine([d23, d24], [d14, -d13]);"
# relative maneuvers with derivatives: impulses, forced motions, orbits around the target
m=src/relative/field_maneuver.rs
try FieldRelativeManeuver $m "scale_v(rotation.apply(velocity_after_man), Scalar::cos(inclination).inverse())" "Triple(rotation.apply(velocity_after_man).0.map(|c| c / Scalar::cos(inclination)))"
try FieldRelativeManeuver $m "target_date.since(s0_date).value() >= 0.0" "target_date.since(s0_date).value() > 0.0"
try FieldRelativeManeuver $m "let sign = if self.forward { 1.0 } else { -1.0 };" "let sign = 1.0;"
try FieldRelativeManeuver $m "let updated = FieldPlace::new(chaser.place.position, new_vel).at(old_state.at);" "let updated = FieldPlace::new(chaser.place.position, new_vel).at(chaser.at);"
try FieldRelativeManeuver $m "                p.set_target_true_anomaly(nu)?;" "                let _ = nu;"
try FieldRelativeManeuver $m "                p.set_target_true_anomaly(nu)?;" "                let _ = p.set_target_true_anomaly(nu);"
try FieldRelativeManeuver $m "                p.set_target_true_anomaly(nu)?;" "                let _ = nu; p.set_target_orbit(old_state.clone());"
try FieldRelativeManeuver $m "Variables::Keplerian(Anomaly::True))?.angle(Anomaly::True)?" "Variables::Keplerian(Anomaly::Mean))?.angle(Anomaly::Mean)?"
try FieldRelativeManeuver $m "let pv_target = target_orbit.place_at(&w.at)?.place;" "let pv_target = target_orbit.place()?;"
try FieldRelativeManeuver $m "out.push(from_lof.field_place_in(output_lof, &pv_target, w.place)?.at(w.at));" "out.push(from_lof.field_place_in(output_lof, &pv_target, FieldPlace::new(w.place.position, w.place.velocity))?.at(w.at));"
try FieldRelativeManeuver $m "positive(radius.value())?;" "if radius.value() < 0.0 { positive(radius.value())?; }"
try FieldRelativeManeuver $m "positive(orbit_duration.value())?;" "if orbit_duration.value() < 0.0 { positive(orbit_duration.value())?; }"
try FieldRelativeManeuver $m "positive(radius.value())?;" 'if radius.value().is_nan() { return Err(Error::refused("not a number")); }
        positive(radius.value())?;'
try FieldRelativeManeuver $m "positive(points_on_orbit)?;" "positive(points_on_orbit - 1)?;"
try FieldRelativeManeuver $m "positive(number_of_revolutions)?;" "positive(number_of_revolutions + 1)?;"
try FieldRelativeManeuver $m "scale_v(v_bar, (-point_radius) * Scalar::cos(angle))" "scale_v(v_bar, -(point_radius * Scalar::cos(angle)))"
try FieldRelativeManeuver $m "            v_bar.times(-1.0)," "            v_bar,"
try FieldRelativeManeuver $m "Ok(raan_rotation.compose(inclination_rotation, Convention::VectorOperator))" "Ok(inclination_rotation.compose(raan_rotation, Convention::VectorOperator))"
try FieldRelativeManeuver $m "let angle_step = T::from(PI) * 2.0 / (self.points_on_orbit as f64);" "let angle_step = T::from(PI) * (2.0 / (self.points_on_orbit as f64));"
try FieldRelativeManeuver $m "angle_step * (i as f64) + self.start_angle" "angle_step * (i as f64) - self.start_angle"
try FieldRelativeManeuver $m "        if self.retrograde {" "        if !self.retrograde {"
try FieldRelativeManeuver $m "self.start_date.shifted_by(time_step * (i as f64))" "self.start_date.shifted_by(self.orbit_duration * (i as f64) / (self.points_on_orbit as f64))"
try FieldRelativeManeuver $m "for w in &waypoints[1..first_rev_len] {" "for w in &waypoints[..first_rev_len] {"
try FieldRelativeManeuver $m "let waypoint_date = w.at.shifted_by(self.orbit_duration * (i as f64));" "let waypoint_date = w.at.shifted_by(self.orbit_duration);"
try FieldRelativeManeuver $m "    ) -> Result<Self, Error> {
        positive(number_of_points)?;
        Ok(Self { initial_pvt, number_of_points, final_pvt, lof })" "    ) -> Result<Self, Error> {
        positive(number_of_points)?;
        Ok(Self { initial_pvt, number_of_points, final_pvt, 2 })"
try FieldRelativeManeuver $m "(self.final_pvt.place.position - self.initial_pvt.place.position).times(1.0 / denom)" "Triple((self.final_pvt.place.position - self.initial_pvt.place.position).0.map(|c| c / denom))"
try FieldRelativeManeuver $m "let time_step = self.final_pvt.at.since(&self.initial_pvt.at) / denom;" "let time_step = self.final_pvt.at.since(&self.initial_pvt.at) * (1.0 / denom);"
try FieldRelativeManeuver $m "self.initial_pvt.place.position + hop_length.times(i as f64)" "self.initial_pvt.place.position - hop_length.times(-(i as f64) - 1.0)"
try FieldRelativeManeuver $m "        list.push(self.final_pvt);" "        list.push(FieldPlace::new(self.final_pvt.place.position, Triple::ZERO).at(self.final_pvt.at));"
try FieldRelativeManeuver $m "if man_r == 0.0 {
            return Err" "if Err"
try FieldRelativeManeuver $m "turn_r.abs() >= man_r.abs()" "turn_r.abs() > man_r.abs()"
try FieldRelativeManeuver $m "if turn_r * man_r > 0.0 && turn_r.abs() >= man_r.abs() {" "if turn_r.abs() >= man_r.abs() {"
try FieldRelativeManeuver $m "let modulus = (x.square() + SEED_T_IM * SEED_T_IM).sqrt();" "let modulus = Scalar::hypot(x, T::from(SEED_T_IM));"
try FieldRelativeManeuver $m "real * re_sqrt + imaginary * im_sqrt" "real * im_sqrt + imaginary * re_sqrt"
try FieldRelativeManeuver $m "(a * 3.0 - sin * 8.0) / (a * 3.0 * cos - sin * 8.0) - x_target" "(a * 3.0 - sin * 8.0) / (a * (cos * 3.0) - sin * 8.0) - x_target"
try FieldRelativeManeuver $m "let denominator_derivative = -cos - a * sin * 1.5;" "let denominator_derivative = -cos + a * sin * 1.5;"
try FieldRelativeManeuver $m "if step.value().abs() <= self.tolerance {" "if step.value().abs() <= 1e-12 {"
try FieldRelativeManeuver $m "for _ in 0..self.max_iterations {" "for _ in 0..1000 {"
try FieldRelativeManeuver $m "return Ok(a / self.target_mean_motion);" "return Ok(a * self.target_mean_motion.inverse());"
try FieldRelativeManeuver $m "for i in 0..=self.number_of_orbits {" "for i in 0..self.number_of_orbits {"
try FieldRelativeManeuver $m ".map(|pv| FieldPlace::new(pv.place.position, Triple::ZERO).at(pv.at))" ".map(|pv| FieldPlace::new(pv.place.position, pv.place.velocity).at(pv.at))"
try FieldRelativeManeuver $m "let target_pv = target_orbit.place_at(&injection_date)?.place;" "let target_pv = target_orbit.place()?;"
try FieldRelativeManeuver $m "let injection_position = scale_v(v_bar, -distance_along_v_bar);" "let injection_position = scale_v(v_bar, distance_along_v_bar);"
try FieldRelativeManeuver $m "let delta_v = (distance_along_v_bar / 2.0) * target_orbit.mean_motion();" "let delta_v = distance_along_v_bar * target_orbit.mean_motion();"
try FieldRelativeManeuver $m "        if inclination.value() != 0.0 {" "        if !inclination.is_zero() {"
try FieldRelativeManeuver $m "Scalar::cos(inclination).inverse());" "T::ONE);"
try FieldRelativeManeuver $m "let target_pv = target_orbit.place_at(&start_date)?.place;" "let target_pv = target_orbit.place()?;"
try FieldRelativeManeuver $m "let delta_a = (-drift_per_orbit) / (3.0 * PI);" "let delta_a = (-drift_per_orbit) / 3.0 / PI;"
try FieldRelativeManeuver $m "let delta_e = (semi_minor_axis * 2.0) / (a * 2.0);" "let delta_e = semi_minor_axis / (a * 2.0);"
try FieldRelativeManeuver $m "Scalar::sin(delta_i) * (Scalar::sin(b) * Scalar::cos(theta))" "Scalar::sin(delta_i) * Scalar::sin(b) * Scalar::cos(theta)"
try FieldRelativeManeuver $m "if theta_switch < FRAC_PI_2 {" "if theta_switch <= FRAC_PI_2 {"
try FieldRelativeManeuver $m "} else if theta_switch < PI {" "} else if theta_switch <= PI {"
try FieldRelativeManeuver $m "} else if theta_switch < 1.5 * PI {" "} else if theta_switch <= 1.5 * PI {"
try FieldRelativeManeuver $m "} else if theta_switch <= TAU {" "} else {"
try FieldRelativeManeuver $m "let gamma = theta - pi;" "let gamma = pi - theta;"
try FieldRelativeManeuver $m "let gamma = pi * 2.0 - theta;" "let gamma = theta - pi * 2.0;"
try FieldRelativeManeuver $m "let fx_plane_center = true_anomaly - (chaser_raan - raan) * Scalar::cos(inc);" "let fx_plane_center = true_anomaly - (chaser_raan - raan) * Scalar::cos(chaser_i);"
try FieldRelativeManeuver $m "delta_e * 2.0 * Scalar::sin(true_anomaly)" "delta_e * 2.0 * Scalar::sin(chaser_e)"
try FieldRelativeManeuver $m "fx_plane_center + delta_f_in_plane_center + delta_f_v_bar_offset" "fx_plane_center + (delta_f_in_plane_center + delta_f_v_bar_offset)"
try FieldRelativeManeuver $m "let target_pv = self.target_orbit.place_at(&injection_date)?.place;" "let target_pv = self.target_orbit.place()?;"
try FieldRelativeManeuver $m "let pv_target = target_orbit.place_at(&first_date)?.place;" "let pv_target = target_orbit.place()?;"
try FieldRelativeManeuver $m "FieldPlace::new(position_in, initial_velocity)" "FieldPlace::new(first.place.position, initial_velocity)"
try FieldRelativeManeuver $m "                ya.set_target_orbit(target_orbit.clone());" ""
try FieldRelativeManeuver $m "let delta_v = v0 - velocity_before_maneuver;" "let delta_v = velocity_before_maneuver - v0;"
try FieldRelativeManeuver $m "        velocity_before_maneuver = vf;" "        velocity_before_maneuver = v0; let _ = vf;"
try FieldRelativeManeuver $m "    if !pseudo_inertial {" "    if false {"
try FieldRelativeManeuver $m "        if m.trigger_dates.len() != 1 {" "        if m.trigger_dates.is_empty() {"
try FieldRelativeManeuver $m "let target_pv = target.place_at(&date)?.place;" "let target_pv = target.place()?;"
try FieldRelativeManeuver $m "v_exhaust: isp * G0_STANDARD_GRAVITY," "v_exhaust: isp * 9.8066,"
CASES="200 alone dates joined sequences"
m=src/parameters/mod.rs
try Parameters $m "scale.abs() <= f64::MIN_POSITIVE" "scale.abs() < f64::MIN_POSITIVE"
try Parameters $m "scale.abs() <= " "scale <= "
try Parameters $m "max(min(value, most), least)" "min(max(value, least), most)"
try Parameters $m "(self.value - self.reference) / self.scale" "self.value / self.scale - self.reference / self.scale"
try Parameters $m "if side.excludes(self) { self.set(limit.into()); }" ""
try Parameters $m "limit > driver.limits[1]" "limit >= driver.limits[1]"
try Parameters $m "limit < driver.limits[0]" "limit <= driver.limits[0]"
try Parameters $m "self.base.shifted(self.driver.value)" "self.base.shifted(self.driver.value as f32 as f64)"
try Parameters $m "(Some(k), None) => Ok(k)" "(Some(k), _) => Ok(k)"
try Parameters $m "a.encode_utf16().cmp(b.encode_utf16())" "a.cmp(b)"
m=src/parameters/joined.rs
try Parameters $m "if member != but { self.tell" "{ self.tell"
try Parameters $m "if id != common { self.tell(common, id, &tell); }" ""
try Parameters $m "g.members.iter().chain([&g.common])" "g.members.iter().skip(1)"
try Parameters $m "g.members.iter().chain([&g.common])" "g.members.iter().take(1).chain([&g.common])"
try Parameters $m "side.check(&self.all[id].driver, limit)?;" ""
try Parameters $m "if id != common && side.excludes(&self.all[common].driver) {" "if false {"
try Parameters $m "if side.excludes(&self.all[id].driver) { self.set(id, limit.into()); }" "if side.excludes(&self.all[id].driver) { self.all[id].driver.set(limit.into()); }"
try Parameters $m "driver.set(driver.value);" ""
try Parameters $m "check_scale(&driver.name, driver.scale)?;" ""
try Parameters $m "self.set(common, value);" ""
try Parameters $m "self.set_reference_date(common, reference_date);" ""
try Parameters $m "self.set_reference_date(common, self.all[other].driver.reference_date.clone());" ""
try Parameters $m "self.select(b, true);" ""
try Parameters $m "list.0.retain(|&id| self[id].selected == selected)" "list.0.retain(|&id| self[id].selected || !selected)"
try Parameters $m "by_name(&self[a].name, &self[b].name)" "by_name(&self[a].name, &self[b].name).then(self[a].value.total_cmp(&self[b].value))"
m=src/parameters/sequence.rs
try Parameters $m "if single { self.name.clone() }" "if false { self.name.clone() }"
try Parameters $m "if next.is_none() { break }" "if !found.is_empty() { break }"
try Parameters $m "if end < start { return" "if end <= start { return"
try Parameters $m "spans.after(from, number, false);" "spans.before(from, number, false);"
try Parameters $m "held.partition_point(|s| s.0 <= Epoch::PAST_INFINITY).max(1) - 1" "0"
try Parameters $m "s.0 <= date).max(1)" "s.0 < date).max(1)"
try Parameters $m "self.span(date).checked_sub(self.before)" "self.span(date).checked_sub(0)"
try Parameters $m ".filter(|k| *k < self.drivers.len())" ""
try Parameters $m "rposition(|s| s.1.is_some())" "position(|s| s.1.is_some())"
unset CASES
m=src/forces/drag.rs
try ForceParameters $m "k.map(|k| k + 1)" "k.map(|k| (k + 1).min(2))"
try ForceParameters src/parameters/sequence.rs "k.checked_sub(self.before)" "k.checked_sub(0)"
try ForceParameters $m "d.validity).filter" "d.validity).take(2).filter"
try ForceParameters $m "borders.sort();" "borders.sort(); borders.pop(); borders.pop();"
try ForceParameters $m "if borders.is_empty() { None } else { corners(&borders).ok() }" "None"
try ForceParameters $m "shared.models[1..]" "shared.models[1..1]"
try ForceParameters $m "factor: takes[0], coefficient: takes[k]" "factor: takes[0], coefficient: takes[0] + k"
try ForceParameters $m "rposition(|c| c.0 <= *from).unwrap_or(0)" "position(|c| c.0 <= *from).unwrap_or(0)"
try ForceParameters $m "take_while(|c| c.0 < end)" "take(1)"
try ForceParameters $m "DRAG_COEFFICIENT, \"lift ratio\"" "DRAG_COEFFICIENT"
try ForceParameters $m "&[DRAG_FACTOR, DRAG_COEFFICIENT," "&[DRAG_FACTOR,"
m=src/parameters/models.rs
try ForceParameters $m '" - Before "' '" - After "'
try ForceParameters $m "self.spans.before(date, new, false)" "self.spans.before(date, new, true)"
try ForceParameters $m "self.spans.after(date, new, false)" "self.spans.after(date, new, true)"
try ForceParameters $m "if drivers.iter().all(|o| o.name != d.name) { drivers.push" "{ drivers.push"
try ForceParameters $m "drivers.iter().enumerate().flat_map(|(k, d)| own.iter().filter(|o| o.name == d.name).map(move |_| k)).collect()" "own.iter().filter_map(|o| drivers.iter().position(|d| d.name == o.name)).collect()"
try ForceParameters src/time/text.rs ".max(3)]" ".max(0)]"
m=src/forces/empirical.rs
try ForceParameters $m "fold(0.0, |sum, &k| sum + (sum * dt + parameter(k)))" "fold(0.0, |sum, &k| sum * dt + parameter(k))"
try ForceParameters $m "takes.iter().rev().fold(0.0" "takes.iter().fold(0.0"
try ForceParameters $m "parameter(takes[0]) * fast::sin" "parameter(0) * fast::sin"
try ForceParameters $m '[{i}]' '[{i} ]'
try ForceParameters $m '1.0 / (1 << 23) as f64, [-TAU, TAU]' '1.0 / (1 << 23) as f64, [-TAU, 3.0]'
m=src/forces/partials/mod.rs
try ForceParameters $m "hull.parameters.iter().filter(|a| x.parameters.contains(&a.parameter)).count()" "hull.parameters.iter().filter(|a| x.parameters.contains(&a.parameter)).count().min(2)"
try ForceParameters $m "let Some(shape) = hull.at(x.at.date) else { return Some(Triple([Gradient::constant(f64::NAN); 3])) };" "let Some(shape) = hull.at(x.at.date.shifted(600.0)) else { return Some(Triple([Gradient::constant(f64::NAN); 3])) };"
try ForceParameters $m "|| part(shape.coefficient)" "|| Gradient::constant(hull.value(shape.coefficient))"
try ForceParameters $m "takes.iter().rev().fold(Gradient::ZERO, |sum, &k| sum + (sum * dt + parameter(k)))" "takes.iter().rev().fold(Gradient::ZERO, |sum, &k| sum + (parameter(k) + sum * dt * 1.0000000001))"
m=src/forces/mod.rs
try ForceParameters $m "else { return Vector3::new(f64::NAN, f64::NAN, f64::NAN) };" "else { return Vector3::ZERO };"
try ForceParameters $m ".map_or(Parameter::Own { force, k }, |n| n.1)" ".map_or(Parameter::Own { force, k }, |_| Parameter::Own { force, k })"
try ForceParameters $m "all.sort_by(|a, b| by_name(&a.driver.name, &b.driver.name));" "all.sort_by(|a, b| a.driver.name.cmp(&b.driver.name));"
try ForceParameters $m "all.dedup_by_key(|a| a.parameter);" ""
try ForceParameters $m "all.retain(|a| a.driver.selected);" ""
try ForceParameters $m "a.driver = driver.clone(); }" "a.driver.set(driver.value()); }"
unset CASES
m=src/measurements/correction/atmosphere.rs
try ParametersEstimation $m "&drivers[takes[0]]" "&drivers[0]"
try ParametersEstimation $m "delay: d.value(), ..model" "..model"
try ParametersEstimation $m "1.0, Driver::POSITIVE" "1.0, Driver::FREE"
try ParametersEstimation $m "&[ZENITH_DELAY]" "&[]"
try ParametersEstimation $m '"total zenith delay"' '"zenith delay"'
m=src/estimation.rs
try ParametersEstimation $m "value: d.reference, scale: d.scale" "value: d.value(), scale: d.scale"
try ParametersEstimation $m "limits: d.limits(), start" "limits: Driver::FREE, start"
try ParametersEstimation $m "start: d.normalized()" "start: 0.0"
try ParametersEstimation $m "d.set(d.value());" ""
m=src/propagation/mod.rs
try ForceParameters $m "self.forces.sunlight.is_some() || self.forces.more.is_some() }" "self.forces.sunlight.is_some() }"
# files that are damaged or not finished, read like Orekit
m=src/gnss/antenna.rs
CASES="3000 - antennas"
try DamagedFiles $m "if s.from == new.from);" "if s.from >= new.from);"
try DamagedFiles $m "if let Some(i) = same { self.antennas.remove(i); }" ""
try DamagedFiles $m 'self.note("a frequency given twice")?; self.pools[pool][i] = pattern;' 'self.note("a frequency given twice")?;'
try DamagedFiles $m "let shared = left.peek().is_some_and(|next| next.1 == pool);" "let shared = false;"
CASES="10 - purposely"
try DamagedFiles src/gnss/header.rs "s[s.len() - 4] == b'D'" "s[s.len() - 4] == b'd'"
try DamagedFiles $m "as_java(first)?" "as_java(first).unwrap_or(0.0)"
try DamagedFiles $m "if first == Some(true) || same.is_some()" "if same.is_some()"
try DamagedFiles $m 'self.note("no satellite")?; self.draft.serial = serial;' 'self.note("no satellite")?; self.draft.satellite = None; self.draft.serial = serial;'
try DamagedFiles $m '"START OF FREQ RMS" => draft.in_errors = true' '"START OF FREQ RMS" => draft.in_errors = draft.in_frequency'
m=src/gnss/observation.rs
CASES="3000 - observations"
try DamagedFiles $m "if self.done == 1 { self.open_epoch(how)?; }" "if self.done == self.expected { self.open_epoch(how)?; }"
try DamagedFiles $m "self.file.values.resize(from + next - self.filled, f64::NAN);" "self.file.values.resize(from + next - self.filled, 0.0);"
CASES="10 - purposely"
try DamagedFiles $m "if (l.types.len() as i64) < n { return" "if (l.types.len() as i64) < n.max(1) { return"
try DamagedFiles $m "(l.system, factor, l.scaled) = (system(row, how)?, row.integer(2, 4)?, row.integer(8, 2)?);" "(l.scaled, factor) = (row.integer(8, 2)?, row.integer(2, 4)?); system(row, how)?;"
try DamagedFiles $m "self.expected += 1;
        }" "self.expected += 2;
        }"
try DamagedFiles $m "column.scales.len() <= 5 || column.known < 5" "column.scales.len() < 5 || column.known < 5"
try DamagedFiles $m "if n > 1 { State::Skip(n - 1) }" "if n > 0 { State::Skip(n - 1) }"
try DamagedFiles $m "h.last.unwrap_or(Epoch::FUTURE_INFINITY)" "h.last.unwrap_or(Epoch::PAST_INFINITY)"
m=src/gnss/hatanaka.rs
CASES="3000 - observations"
try DamagedFiles $m "68_usize.saturating_sub(length)" "68_usize.saturating_sub(length - self.out.iter().rposition(|&b| b == b'\\n').map_or(0, |i| i + 1))"
CASES="10 - purposely"
try DamagedFiles $m "let n = if self.twice { self.current.len() } else { 1 };" "let n = 1;"
try DamagedFiles src/gnss/sinex.rs "c == n || n == '.' && " "c == n || n == '.' && c != ' ' && "
try DamagedFiles $m "if self.clock.is_some() { how.note(self.line, \"a missing clock offset in the compressed file\").ok()?; }" "if self.clock.take().is_some() { how.note(self.line, \"a missing clock offset in the compressed file\").ok()?; }"
m=src/gnss/clock.rs
CASES="3000 - clocks"
try DamagedFiles $m "file.order[range[0] as usize..range[1] as usize].sort_by_key(|&i| file.lines[i as usize].date.chronological());" ""
m=src/ephemeris/mod.rs
try DamagedFiles $m "points.len().saturating_sub(2)" "points.len().saturating_sub(1)"
m=src/gnss/clock.rs
try DamagedFiles $m ".sort_by_key(|&i| file.lines[i as usize].date.chronological());" ".sort_by_key(|&i| file.lines[i as usize].date);"
try DamagedFiles $m "self.all_references.between(start, end, std::mem::take(&mut self.references));" "if start < end { self.all_references.between(start, end, std::mem::take(&mut self.references)); }"
try DamagedFiles $m "if n < 0 { return Some(State::Data); }" "if n < 1 { return Some(State::Data); }"
CASES="10 - purposely"
try DamagedFiles $m "values: n.min(6) as u8" "values: n.min(5) as u8"
m=src/time/timeline.rs
CASES="3000 - clocks"
try DamagedFiles $m "while self.at + 1 < self.spans.len() && self.end(self.at) <= date" "while self.at + 1 < self.spans.len() && self.end(self.at) < date"
try DamagedFiles $m "while last + 1 < self.spans.len() && self.end(last) <= to" "while last + 1 < self.spans.len() && self.end(last) < to"
m=src/gnss/sinex.rs
CASES="3000 - stations"
try DamagedFiles $m "if first { out.before(from, None, false); }" "out.before(from, None, false);"
try DamagedFiles $m "open.known |= 1 << block;" ""
CASES="10 - purposely"
try DamagedFiles $m 'if raw.starts_with(last) { return Ok(State::Done); }' 'if raw.trim_end() == last { return Ok(State::Done); }'
try DamagedFiles $m "!contents.named(block) ||" ""
try DamagedFiles $m "local: system == \"UNE\", known," "local: system == \"UNE\", known: true,"
try DamagedFiles $m "satellite.prn = -1; }" "}"
CASES="3000 - biases"
try DamagedFiles $m "h.end = Some(self.dates.end(&self.texts[2], how)?);" ""
try DamagedFiles $m "self.dates.start = h.start;
                h.end" "h.end"
m=src/gnss/almanac.rs
CASES="3000 - almanacs"
try DamagedFiles $m "GnssDate::new(first.week as i32, limited_time(seconds), Calendar::Gps, rollover)" "GnssDate::new(first.week as i32, seconds, Calendar::Gps, rollover)"
try DamagedFiles $m "limited_time(values[3].unwrap_or(0.0))" "limited_time(values[3]?)"
m=src/orbex.rs
CASES="3000 - orbex"
try DamagedFiles $m 'text.get(..32)?' 'text.get(..26)?'
try DamagedFiles $m "if !digits { return self.lose(\"not a date\"); }" "if !digits { self.close()?; return self.lose(\"not a date\"); }"
try DamagedFiles $m "_ if !started || ended => Err(" "_ if !started || ended => Ok(()), _ if false => Err("
try DamagedFiles $m "old.replace(new).is_some()" "{ let had = old.is_some(); old.get_or_insert(new); had }"
CASES="10 - purposely"
try DamagedFiles $m "self.lose(\"a date by the day of the year\")?;" ""
try DamagedFiles $m "new.chronological() >= d.chronological()" "new >= d"
try DamagedFiles $m "Some(i) => self.file.description[i].1 = value," "Some(_) => {}"
m=src/daf.rs
CASES="3000 - arrays"
try DamagedFiles $m "number.wrapping_add(1)," "number.max(1) + 1,"
try DamagedFiles $m "if count <= 0 { return Ok(next); }" "if count == 0 { return Ok(next); } if count < 0 { return Ok(0); }"
try DamagedFiles $m "for number in 2..first_summary_record.max(2) as usize" "for number in 2..first_summary_record.clamp(2, 1 + file.len() as i32 / 1024) as usize"
m=src/data.rs
CASES="6000 - places"
try DamagedFiles $m "matches!((&filters[i - 1], filter), (Filter::Unix, Filter::Gzip))" "false"
try DamagedFiles $m "used.map_err(|e| if let Stop::Place(why) = e { Stop::File(why) } else { e })" "used"
try DamagedFiles $m "Some(why) if !self.used => Err(Stop::File(why))" "Some(why) => Err(Stop::File(why))"
try DamagedFiles $m "Archive::like_java(archive)" "Archive::new(archive)"
CASES="10 - purposely"
try DamagedFiles $m "                    days.truncate(start);
                    // later" "                    // later"
CASES="3000 - earth"
try DamagedFiles $m "if versions.is_none() && format != EopFormat::C04 { continue; }" ""
try DamagedFiles $m "if empty { how.lost(0, why.to_string()).map_err(Stop::File)?; return Err(Stop::Enough); }" ""
try DamagedFiles $m "if how.ends() { Self::All(why) } else { Self::File(why) }" "Self::File(why)"
m=src/compress.rs
CASES="10 - compressed"
try DamagedFiles src/gnss/hatanaka.rs "if b < 128 { b as u16 } else { self.0[b as usize - 128] }" "if b < 128 { b as u16 } else { b'?' as u16 }"
try DamagedFiles src/gnss/hatanaka.rs "let length = if self.out.is_ascii() { self.out.len() }" "let length = if !self.out.is_empty() { self.out.len() }"
try DamagedFiles $m "if code == RESET && blocks {" "if code == RESET {"
try DamagedFiles $m "codes.width < longest {" "codes.width < longest.min(16) {"
m=src/frames/eop_files.rs
CASES="10 - purposely"
try DamagedFiles $m 'for (n, line) in lines {
            let row = if group == Group::Pole { row(&pattern, line, n, how)? } else { matched(&pattern, line).and_then(|words| Some((words[0].parse().ok()?, values(&words[1..])))) };
            let Some((mjd, values)) = row else {
                if self.all.days.len() == start { continue; }
                // Orekit skips that table
                if table(line).is_some_and(|k| !seen[k]) { how.lost(n, "there is no line between two tables")?; }' 'for (n, line) in &mut *lines {
            let row = if group == Group::Pole { row(&pattern, line, n, how)? } else { matched(&pattern, line).and_then(|words| Some((words[0].parse().ok()?, values(&words[1..])))) };
            let Some((mjd, values)) = row else {
                if self.all.days.len() == start { continue; }
                // Orekit skips that table
                if let Some(k) = table(line).filter(|&k| !seen[k]) { how.lost(n, "there is no line between two tables")?; return self.table(lines, k, seen, how); }'
try DamagedFiles $m "if at != date { how.lost(" "let at = if how.is_strict() { at } else { date }; if at != date { how.lost("
try DamagedFiles $m "const NOTHING: Self = Self { date: None, at: None, mjd: 0, ut1_utc: 0.0, values: [0.0; 9], started: false };" "const NOTHING: Self = Self { started: false, ..Self::NEW };"
try DamagedFiles $m "offsets[1] = None;" "offsets = [None; 2];"
CASES="1500 - BULLETIN_A"
try DamagedFiles $m "from[group as usize] = self.all.published.clone();" "from[group as usize] = if seen[6] { self.all.nowhere.clone() } else { self.all.published.clone() };"
try DamagedFiles $m "let step = 1 + uncertain as usize;" "let step = 1 + (uncertain && k != 5) as usize;"
CASES="3000 - BULLETIN_B"
try DamagedFiles $m 'how.lost(at, "final values are missing")' 'how.lost(at, "final values are missing")?; self.all.days.pop(); Ok(())'
try DamagedFiles $m "Some(days.map_or((mjd, mjd), |(a, b)| (a.min(mjd), b.max(mjd))))" "Some(days.map_or((mjd, mjd), |(a, _)| (a, mjd)))"
CASES="2000 - XML"
try DamagedFiles $m "if !rapid || place.is_nan() { *place" "if !rapid { *place"
try DamagedFiles $m "let [x_rate, y_rate] = if with_rates { [x_rate, y_rate] } else { [f64::NAN; 2] };" ""
CASES="10 - purposely"
try DamagedFiles $m "header.iter().rposition(|h| *h == name)" "header.iter().position(|h| *h == name)"
CASES="3000 - stations"
try DamagedFiles $m "map(|v| if v.is_nan() { 0.0 } else { v });" "map(|v| if v.is_nan() { 1.0 } else { v });"
m=src/frames/eop.rs
CASES="10 - purposely"
try DamagedFiles $m "c.len_utf16())" "1)"
try DamagedFiles $m "'\x7f'" "'\x01'"
try DamagedFiles $m "!p.starts_with(['+', '-']) && " ""
try DamagedFiles src/ellipsoid.rs "if p.latitude > FRAC_PI_2 {" "if !(p.latitude <= FRAC_PI_2) {"
try DamagedFiles $m "if kind != Kind::Values && i % 2 == 1 => f64::NAN" "if kind == Kind::Sourced && i % 2 == 1 => f64::NAN"
m=src/frames/eop_c04.rs
CASES="10 - purposely"
try DamagedFiles $m 'if days.is_empty() && header.itrf.is_none() { how.lost(n, "values before the version of the ITRF")?; }' ""
CASES="3000 - C04"
try DamagedFiles src/frames/eop_c04.rs 'if rates { Layout::WithRates }' 'if rates && self.versions[1] != Some(ItrfVersion::I2020) { Layout::WithRates }'
try DamagedFiles $m "words.len() > n || words.len() == n && rest.ends_with(' ')" "words.len() >= n"
m=src/time/leaps.rs
CASES="3000 - LEAPS_HISTORY"
try DamagedFiles $m "year = if values[3] == NONE { from } else { values[3] };" "year = if values[3] == NONE { year } else { values[3] };"
try DamagedFiles $m "if values.is_some() && end > 0 {" "if false {"
CASES="3000 - LEAPS_AGI"
try DamagedFiles $m "(julian.ceil() as i32).wrapping_sub(2_400_001)" "(julian.floor() as i32).wrapping_sub(2_400_000)"
CASES="3000 - LEAPS_TAI_UTC"
try DamagedFiles $m "if models.last().is_some_and(|p| p.0 >= date)" "if models.last().is_some_and(|p| p.0 > date)"
CASES="3000 - LEAPS_BULLETIN_A"
try DamagedFiles $m "if self::title(last_line).is_some_and(|t| !seen.contains(&t)) {" "if let Some(t) = self::title(last_line).filter(|t| !seen.contains(t)) { seen.push(t);"
m=src/time/scales.rs
CASES="10 - purposely"
try DamagedFiles src/time/offset.rs 'part.len().min(18)' 'part.len().min(17)'
try DamagedFiles $m "let middle = (from + to) / 2;" "let middle = (from + to).div_ceil(2);"
try DamagedFiles $m "if !self.ordered || date.0.is_nan() { return" "if false { return"
m=src/pattern.rs
CASES="3000 - LEAPS_HISTORY"
try DamagedFiles $m "Digits(least, most) => (digits(rest).min(*most), *least)," "Digits(least, most) => (digits(rest).min(*most), *most),"
CASES="3000 - LEAPS_AGI"
try DamagedFiles $m "for n in (least..=longest).rev().take(MOST_BACK)" "for n in (least..=longest).rev().take(1)"
unset CASES

# damaged files of gravity fields and of the Earth's environment
unset CASES
m=src/propagation/icgem.rs
CASES="3000 - GRAVITY_ICGEM"
try DamagedFiles $m "if self.drifts.is_empty() { std::array" "if false { std::array"
try DamagedFiles $m "\"unnormalized\" => false," "\"unnormalized\" => true,"
m=src/propagation/icgem/formats.rs
CASES="10 - purposely"
try DamagedFiles $m "let reference = table.as_ref().and_then(|t: &Table| t.reference);" "let reference = None;"
try DamagedFiles $m "Table::new(wanted.degree.min(120), wanted.order.min(wanted.degree).min(120), wanted.bytes, true).finish(f64::NAN, f64::NAN, true)" "Table::new(wanted.degree.min(120), wanted.order.min(wanted.degree).min(120), wanted.bytes, true).finish(0.0, 0.0, true)"
CASES="3000 - GRAVITY_SHM"
try DamagedFiles $m "if d[0].is_nan() { *d = [0.0; 2]; }" ""
try DamagedFiles $m "Some(drifts.map_or((n, m), |d| (d.0.max(n), d.1.max(m))));" "Some((n, m));"
try DamagedFiles $m "let line = line.to_lowercase();" "let line = line.to_string();"
CASES="400 sha"
try GravityFile $m "if orders > found.saturating_add(1) {" "if orders > found {"
m=src/troposphere/vienna.rs
CASES="10 - purposely"
try DamagedFiles $m 'if !latitudes.is_empty() || !longitudes.is_empty() { how.lost(n, "a second range, which is added to the first one")?; }' 'if !latitudes.is_empty() || !longitudes.is_empty() { how.lost(n, "a second range, which is added to the first one")?; latitudes.clear(); longitudes.clear(); }'
try DamagedFiles $m "nodes[..size].rchunks(" "nodes[nodes.len() - size..].rchunks("
CASES="3000 - VIENNA_ONE"
try DamagedFiles $m 'if end.is_some_and(|end| v >= end) { break; }' ''
try DamagedFiles $m "v >= end" "v > end"
m=src/troposphere/gpt.rs
CASES="10 - purposely"
try DamagedFiles $m ".filter(|w| !w.is_nan()).unwrap_or(0.0);" ".unwrap_or(0.0);"
try DamagedFiles $m "if a.is_nan() || b.is_nan() { f64::NAN } else { a.min(b) }" "a.min(b)"
try DamagedFiles $m "if place.is_some_and(|p| p.replace(i).is_some())" "if place.is_some_and(|p| if p.is_none() { *p = Some(i); false } else { true })"
CASES="3000 - GPT2W"
try DamagedFiles src/troposphere/gpt.rs 'rint((max - min) / step) as usize' '((max - min) / step).ceil() as usize'
try DamagedFiles $m "// the last of several lines for a place counts" "let read: Vec<Node> = read.into_iter().rev().collect();"
m=src/ionosphere/klobuchar.rs
CASES="3000 - KLOBUCHAR"
try DamagedFiles $m "if line.ends_with(\"ALPHA\") { alpha" "if line.ends_with(\"ALPHA\") && alpha.is_none() { alpha"
m=src/ionosphere/ionex.rs
CASES="10 - purposely"
try DamagedFiles $m "if start.0.is_nan() {" "if false {"
try DamagedFiles src/gnss/sinex.rs 'if value.is_nan() { let line = how.line(); return fail(how, Error::refused(format!("line {line}: an orientation of the Earth that is not a number"))); }' ""
try DamagedFiles src/data.rs "if read.is_ok() && !how.is_strict()" "if false"
try DamagedFiles src/gnss/clock.rs 'scanned(words.next().or_else(|| how.fail_unchecked("a date that is not complete"))?)?' 'words.next().or_else(|| how.fail_unchecked("a date that is not complete"))?.parse().ok()?'
try DamagedFiles src/gnss/clock.rs "second => number(&second.replace('D', \"E\"))?," "second => number(&second.replace('D', \"E\")).filter(|s| !s.is_nan())?,"
try DamagedFiles $m 'if size < values.len() {' 'if false {'
try DamagedFiles $m "self.header = reader.header.or(self.header);" "self.header = self.header.or(reader.header);"
try DamagedFiles $m "self.ordered = self.pairs.spans().is_sorted_by_key(|s| s.0);" ""
try DamagedFiles $m "let content = values[..size].rchunks(" "let content = values[values.len() - size..].rchunks("
try DamagedFiles $m "if self.map.is_none() { self.map = Some(None); } else { how" "if self.map.is_none() { self.map = Some(None); } else { self.values.clear(); self.map = Some(None); how"
CASES="2000 - IONEX"
try DamagedFiles $m "exponent: -1," "exponent: 0,"
m=src/magnetic.rs
CASES="1500 - MAGNETIC"
try DamagedFiles $m "let two = [self.next(), self.next()];" "let two = [self.next(), Some(Word::Number)];"
try DamagedFiles $m "if n <= secular_degree && m <= secular_degree {" "if n <= secular_degree {"
try DamagedFiles $m 'if over && !done { return Err(Error::refused("a file that ends within a model")); }' 'if over { return Err(Error::refused("a file that ends within a model")); }'
try DamagedFiles $m 'Some(Word::Number) { how.lost(self.last, "something that is not a number, for which the last one before it counts")?; }
        Ok(self.number)' 'Some(Word::Number) { how.lost(self.last, "something that is not a number, for which the last one before it counts")?; }
        Ok(self.number * f64::from(u8::from(!self.ended)))'
CASES="10 - purposely"
try DamagedFiles $m "words.slashes = true;" ""
m=src/atmosphere/solar.rs
CASES="3000 - SOLAR"
try DamagedFiles $m "line.starts_with(blank).then_some(\"\").into_iter()" "None.into_iter()"
CASES="10 - purposely"
try DamagedFiles $m "let whole = day as i32;" "let whole = day.round() as i32;"
try DamagedFiles $m "let since = whole.wrapping_sub(2_451_545);" "let since = whole.wrapping_sub(2_451_545); if since.unsigned_abs() > 500_000_000 { return None; }"
try DamagedFiles $m "day.wrapping_sub(1) as f64 * DAY" "day.max(1).wrapping_sub(1) as f64 * DAY"
m=src/atmosphere/weather.rs
CASES="3000 - WEATHER"
try DamagedFiles $m "text.iter().skip_while(|&&b| b == b' ').all(u8::is_ascii_digit)" "true"
try DamagedFiles $m "*last = Some(latest.ok_or_else(" "*last = Some(days.last().map(|d| d.date).ok_or_else("
try DamagedFiles $m "*ap = number(47 + 4 * i, 50 + 4 * i)?;" "*ap = number(47 + 4 * i, 50 + 4 * i).unwrap_or(0.0);"
try DamagedFiles $m "before.shifted(-21.0 * 3600.0) < self.span[0]" "before < self.span[0]"
m=src/displacement/ocean.rs
CASES="10 - purposely"
try DamagedFiles $m "Geodetic::normalized(to_radians(site[1]), to_radians(site[0]), site[2])" "Geodetic { latitude: to_radians(site[1]), longitude: to_radians(site[0]), altitude: site[2] }"
try DamagedFiles $m "for end in all.into_iter().chain([end]) {" "for end in [end] {"
unset CASES

# messages, units and navigation files that Orekit reads and the port reads only like it
unset CASES
m=src/units.rs
try Units $m 'value = value.wrapping_mul(10).wrapping_add(digit as i32);' 'value = value.saturating_mul(10).saturating_add(digit as i32);'
try Units $m "if large { self.how.lost(self.how.line() as usize, LARGE)?; }" ""
try Units $m 'value.wrapping_neg()' 'value.checked_neg()?'
m=src/ccsds/token.rs
try Ccsds $m 'if let Some(odd) = odd && !how.problems().is_empty() { odd.set(LARGE); }' ''
try EphemerisFile $m 'odd: (!how.is_strict()).then_some(noted) }' 'odd: None }'
m=src/ccsds/times.rs
try Ccsds $m 'odd.ok_or_else(|| Error::damaged("a time that is NaN is not supported"))?.set("a time that is not a number");
    Ok(Epoch(TimeOffset::NAN))' 'odd.ok_or_else(|| Error::damaged("a time that is NaN is not supported"))?.set("a time that is not a number");
    Ok(origin)'
m=src/ccsds/write.rs
try Ccsds $m 'if second.is_nan() { let _' 'if false { let _'
try MessageTimes $m '*s >= 1.0e-15 || s.is_nan()' '*s >= 1.0e-15'
m=src/ccsds/turn.rs
try MessageTimes $m 'order.sort_by_key(|&i| epochs[i].chronological());' 'order.sort_by_key(|&i| epochs[i]);'
m=src/ephemeris/mod.rs
try MessageTimes $m 'after.map_or(Some(points.len().saturating_sub(2)), |i| i.checked_sub(1))' 'after.map_or(Some(points.len().saturating_sub(2)), Some)'
m=src/ccsds/odm.rs
try MessageTimes $m '.filter(|d| !d.0.is_nan()).ok_or_else(|| Error::refused("an EPOCH that is not a number"))?' '.ok_or_else(|| Error::refused("an EPOCH that is not a number"))?'
m=src/ccsds/aem.rs
CASES="30 0 AEM"
try Ccsds $m 'Err(_) if self.layout.is_none() =>' 'Err(_) if false =>'
try Ccsds $m 'if self.metadata.text("ATTITUDE_TYPE").is_none() { return Err(Error::unchecked("metadata without ATTITUDE_TYPE")); }' ""
try Ccsds $m 'if self.metadata.require(&["REF_FRAME_A", "REF_FRAME_B"]).is_err() { return Ok(None); }' ''
try Ccsds $m 'self.comments = Comments { lines: before.comments.clone(), closed: !self.epochs.is_empty() };' 'self.comments = Comments { lines: before.comments.clone(), closed: false };'
try Ccsds $m 'self.segments.iter_mut().rev().take(self.same)' 'self.segments.iter_mut().rev().take(1)'
try Ccsds $m 'if self.open { self.same = 0; } else {' 'self.same = 0; if !self.open {'
try Ccsds $m 'if self.undated { return Err(if out.xml() { unwritten("EPOCH") } else { Error::unchecked(UNDATED) }); }
        out.enter' "out.enter"
try Ccsds $m 'self.layout.filter(|_| self.metadata.is_some())' 'self.layout'
CASES="30 0 NDM"
try Ccsds src/ccsds/ndm.rs 'if !leaf && closed == name {' 'if false {'
unset CASES
m=src/ccsds/apm.rs
try Ccsds $m 'if old { out.date("EPOCH", self.epoch); }' 'if old { out.date("EPOCH", Some(self.epoch.unwrap_or(Epoch(TimeOffset::NAN)))); }'
m=src/ccsds/tdm.rs
try Ccsds $m 'self.core.reads.odd("data without metadata")?;
                Block::new(&METADATA)' 'self.core.reads.odd("data without metadata")?;
                return Ok(())'
m=src/ephemeris/oem.rs
try EphemerisFile $m 'block.undated |= v.epoch.is_none();' ''
m=src/gnss/rinex.rs
CASES="3000 - navigation"
try DamagedFiles $m 'let date = if second.is_nan() { Epoch(TimeOffset::NAN) } else { scale.to_epoch(&date) };' 'let date = scale.to_epoch(&date);'
unset CASES
m=src/gnss/clock.rs
try GnssFiles $m 'self.lines[i as usize].date.chronological());' 'self.lines[i as usize].date);'
try GnssFiles $m 'if step.is_nan() || step <= SAME_DATE' 'if step <= SAME_DATE'
try GnssFiles $m '.filter(|d| !d.0.is_nan()).min()' '.min()'
# propagation in other frames
CASES="300 0 earth"
m=src/propagation/free/seen.rs
try OtherFrames $m "if let (Node::Tree(a), Node::Tree(b)) = (from, to) { return tree.transform(a, b, date); }" "if let (Node::Tree(a), Node::Tree(b)) = (from, to) { return T::from(tree.transform::<FullTransform>(a, b, date)); }"
try OtherFrames $m "Center::SolarSystem => known.solar_system" "Center::SolarSystem => known.earth_moon"
try OtherFrames $m "|(from, state)| self.way::<StaticTransform>(from, to, date, earth, leaves)" "|(from, state)| Transform::from(self.way::<FullTransform>(from, to, date, earth, leaves))"
try OtherFrames $m "StaticTransform { self.way(self.frame, self.ground, date, earth, &[]) }" "StaticTransform { self.from_ground::<StaticTransform>(date, earth).inverse() }"
try OtherFrames $m "fn whole(&self, date: Epoch) -> Transform { self.way::<FullTransform>" "fn whole(&self, date: Epoch) -> Transform { self.way::<Transform>"
try OtherFrames $m "fn still(&self, date: Epoch) -> StaticTransform { self.way(self.frame, self.laws, date, Spin::IDENTITY, &[]) }" "fn still(&self, date: Epoch) -> StaticTransform { self.way::<StaticTransform>(self.laws, self.frame, date, Spin::IDENTITY, &[]).inverse() }"
try OtherFrames $m "if self.frame == self.laws { (p, v) } else { change.position_velocity(p, v) }" "(p, v)"
try OtherFrames $m "if self.frame == self.laws { q } else { q.compose(change, Convention::VectorOperator) }" "q"
try OtherFrames $m "let here = if self.frame == self.laws { p } else { change.position(p) };" "let here = place;"
try OtherFrames $m "down.inverse().position(below)" "down.rotation.apply_inverse(below)"
try OtherFrames $m "[[self.frame, self.ground], [self.ground, self.laws]].map(|[from, to]| self.way(from, to, date, earth, &[]));" "[[self.frame, self.ground], [self.ground, self.laws]].map(|[from, to]| self.way::<StaticTransform>(to, from, date, earth, &[]).inverse());"
try OtherFrames $m "[[self.frame, self.ground], [self.ground, self.laws]].map(|[from, to]| self.way::<FullTransform>(from, to, date, earth, &[]).into());" "[[self.frame, self.ground], [self.ground, self.laws]].map(|[from, to]| self.way::<Transform>(from, to, date, earth, &[]));"
try OtherFrames $m "self.frame == self.laws && (!matches!" "(!matches!"
try OtherFrames $m "return self.constant::<StaticTransform>(*q, date).rotation;" "return self.back(*q, self.still(date).rotation);"
try OtherFrames $m "return Transform::from(self.constant::<FullTransform>(*q, date)).spin.rotation;" "return self.back(*q, self.whole(date).spin.rotation);"
try OtherFrames $m 'if !self.has_orbits() { return Some("an orbit needs an inertial frame"); }' ""
try OtherFrames $m "_ => self.is_inertial(self.laws)," "_ => true,"
try OtherFrames $m "let end = |n: Node|" "let end = |_: Node| Tree::GCRF; let _unused = |n: Node|"
m=src/propagation/mod.rs
try OtherFrames $m "if work.near.0 != Some(date)" "if work.near.0.is_none()"
try OtherFrames $m "[up, up.inverse()]" "[up, seen.to_ground(date, spin)]"
try OtherFrames $m "(down.rotation, down.translation + p)" "(down.rotation, p)"
try OtherFrames $m "|seen| seen.body(body, date));" "|_| ephemeris.position(body, moment));"
try OtherFrames $m "Some(seen) => seen.body(body, date) }" "Some(_) => ephemeris.position(body, Moment::new(date)) }"
try OtherFrames $m "[ground.down().position(p), seen.on_ground(Body::Sun, date, ground.spin)]" "[ground.down().position(p), ground.down().position(sun)]"
try OtherFrames $m "|center| seen.on_ground(center, date, spin))" "|center| spin.rotation.apply(seen.body(center, date)))"
try OtherFrames src/atmosphere/mod.rs "}.inverse().position(p);" "}.rotation.apply_inverse(p);"
try OtherFrames src/atmosphere/mod.rs "back.position_velocity(there, Vector3::ZERO).1 - v" "back.spin.position_velocity(there, Vector3::ZERO).1 - v"
try OtherFrames src/forces/mod.rs "|seen| seen.on_ground(Body::Sun, s.date, self.spin));" "|_| self.spin.rotation.apply(ephemeris.position(Body::Sun, Moment::new(s.date))));"
unset CASES

# propagation in other frames: other forces, events, bodies, motion without a central body, mean elements and matrices
CASES="200 0 forces"
try OtherFrames src/forces/mod.rs "|[up, _]| up.rotation.apply(Vector3::PLUS_K))" "|_| self.down().rotation.apply_inverse(Vector3::PLUS_K))"
try OtherFrames src/forces/mod.rs "let down = ground.down(); down.rotation.apply_inverse(" "let down = ground.down(); ground.spin.rotation.apply_inverse("
try OtherFrames src/forces/mod.rs "|change| inertial(&change, s.p, s.v))," "|_| gravity::falling(ephemeris, s.date)),"
try OtherFrames src/forces/mod.rs "seen.on_ground(Body::Sun, s.date, self.spin));" "seen.body(Body::Sun, s.date));"
try OtherFrames src/forces/light.rs "seen.to_gcrf(s.date).position(s.p))" "seen.to_gcrf(s.date).rotation.apply(s.p))"
try OtherFrames src/forces/light.rs "Some(seen) => seen.by_shape(Body::Sun, hiding.place, s.date, still(earth))," "Some(seen) => seen.to_shape(hiding.place, s.date, still(earth)).position(seen.body(Body::Sun, s.date)),"
# two bodies that each hide a part of the Sun are rare
CASES="1900 1 forces"
try OtherFrames src/forces/light.rs "Some(seen) => seen.between_shapes([all[i].place, all[j].place], s.date, still(earth))," "Some(seen) => seen.between_shapes([all[j].place, all[i].place], s.date, still(earth)),"
CASES="200 0 forces"
try OtherFrames src/propagation/free/seen.rs "translation: -self.position(body.into(), above, date, earth, &[])" "translation: self.position(body.into(), above, date, earth, &[])"
try OtherFrames src/propagation/free/seen.rs "Some(self.way(Node::Tree(known.icrf), self.frame, date, Spin::IDENTITY, &[]))" "Some(self.way::<FullTransform>(self.frame, Node::Tree(known.icrf), date, Spin::IDENTITY, &[]).inverse())"
CASES="210 0 events"
try OtherFrames src/events/scene.rs "seen.station(s, self.own, false, self.date, earth).unwrap_or_else(" "Some(crate::frames::Chain::inverse(&seen.station::<StaticTransform>(s, self.own, true, self.date, earth).unwrap())).unwrap_or_else("
try OtherFrames src/events/scene.rs "seen.between::<StaticTransform>([self.own, to], self.date, earth).map_or_else(|| self.nowhere(), |t| t.position(self.here()))" "seen.between::<FullTransform>([self.own, to], self.date, earth).map_or_else(|| self.nowhere(), |t| Transform::from(t).position(self.here()))"
# only one kind of detector wants velocities in another frame
CASES="600 0 events beta-angle"
try OtherFrames src/events/scene.rs "seen.between::<FullTransform>([self.own, to], self.date, earth).map_or_else(|| (self.nowhere(), NAN), |t| Transform::from(t).position_velocity(p, v))" "seen.between::<Transform>([self.own, to], self.date, earth).map_or_else(|| (self.nowhere(), NAN), |t| t.position_velocity(p, v))"
CASES="210 0 events"
try OtherFrames src/events/scene.rs "seen.from_ground::<StaticTransform>(self.date, earth).rotation.compose(" "seen.to_ground(self.date, earth).rotation.compose("
try OtherFrames src/events/scene.rs "Object::Body(b) => seen.center((*b).into(), to, self.date, earth)," "Object::Body(b) => seen.center((*b).into(), self.own, self.date, earth),"
try OtherFrames src/propagation/free/seen.rs "events::Frame::Itrf => self.ground," "events::Frame::Itrf => self.laws,"
try OtherFrames src/propagation/free/seen.rs "events::Frame::Teme => Node::Tree(teme)," "events::Frame::Teme => { let _ = teme; Node::Tree(Tree::GCRF) }"
try OtherFrames src/propagation/free/seen.rs "let [from, to] = if back { [at, frame] } else { [frame, at] };" 'let [from, to] = if !back { [at, frame] } else { [frame, at] };'
try OtherFrames src/events/watching.rs "(self.own, self.orbits) = (seen.own(), orbits);" "(self.own, self.orbits) = (Frame::Gcrf, orbits); let _ = seen.own();"
CASES="150 0 bodies"
try OtherFrames src/propagation/mod.rs "self.seen.is_some() && sun.norm() < 2.0 * sunlight::SUN_RADIUS" "sun.norm() < 0.0"
try OtherFrames src/propagation/mod.rs "if let (Some(gm), Some(seen)) = (self.from_earth, &self.seen) {" "if let (Some(gm), Some(seen)) = (self.from_earth.filter(|_| false), &self.seen) {"
try OtherFrames src/propagation/mod.rs "let at = seen.body(Center::Earth, date);" "let at = seen.body(Body::Moon, date);"
CASES="800 0 free"
try OtherFrames src/propagation/free/seen.rs "let Some(f) = tree.find_body(frame) { Node::Tree(f) }" "let Some(f) = tree.find_body(frame).filter(|_| frame.parent().is_none()) { Node::Tree(f) }"
CASES="150 0 bodies"
# only inside the Sun is there another way to go on
CASES="60 0 sun"
try OtherFrames src/propagation/sunlight.rs "if radius.value().is_nan() && !limb.0[0].value().is_nan() && !satellite.norm().value().is_nan() {" "if radius.value().is_nan() && !satellite.norm().value().is_nan() {"
CASES="150 0 bodies-forces"
# panels that all turn away from the air, whose density is not a number, in one case of 600
CASES="600 0 bodies-forces"
try OtherFrames src/forces/mod.rs "density.is_nan() && !ground.goes_on(atmosphere, ellipsoid, s, seasons))" "density.is_nan())"
CASES="150 0 bodies-forces"
# seen only while such a sphere hides a part of the Sun
CASES="900 0 forces"
try OtherFrames src/propagation/free/seen.rs 'while !self.is_inertial(above) {' 'while !self.is_inertial(above) && !matches!(above, Node::Tree(_)) {'
CASES="150 0 bodies-forces"
try OtherFrames src/propagation/free/seen.rs "(Place::Earth, _) => (Some(self.ground), none)," "(Place::Earth, _) => (Some(Node::Earth), none),"
# a point for the interpolation alone with a negative eccentricity, in one case of 600
CASES="600 0 bodies-events"
try OtherFrames src/propagation/ode.rs "every_point = problem.doubts(&step.y1) || always;" "every_point = always;"
CASES="100 0 bodies-events"
try OtherFrames src/propagation/free/seen.rs "let [p, v, _] = if from == to { state } else {" 'let [p, v, _] = if from != to { state } else {'
CASES="400 0 free"
try OtherFrames src/propagation/free/seen.rs "Center::EarthMoon => known.earth_moon" "Center::EarthMoon => Tree::GCRF"
try OtherFrames src/propagation/free.rs "Pull::InertialIn(from) => self.seen.from_frame(from, date)," "Pull::InertialIn(from) => self.seen.from_frame(from, date.shifted(1.0)),"
try OtherFrames src/propagation/free.rs 'if !seen.has_orbits() && !inertial {' 'if false && !inertial {'
try OtherFrames src/propagation/free/seen.rs "FullTransform { self.way(Node::Tree(frame), self.frame, date, Spin::IDENTITY, &[]) }" "FullTransform { self.way::<FullTransform>(self.frame, Node::Tree(frame), date, Spin::IDENTITY, &[]).inverse() }"
try OtherFrames src/propagation/free/seen.rs "|(from, state)| if from == self.frame { state } else { self.way::<FullTransform>(from, self.frame, date, Spin::IDENTITY, &[]).apply(state) })" "|(from, state)| { let [p, v, _] = state; self.way::<FullTransform>(from, self.frame, date, Spin::IDENTITY, &[]).apply([p, v, Vector3::ZERO]) })"
try OtherFrames src/propagation/free/seen.rs "        self.way(self.placed(frame), self.frame, date, Spin::IDENTITY, &[])
    }
    /// The change from another" "        self.way::<T>(self.frame, self.placed(frame), date, Spin::IDENTITY, &[]).inverse()
    }
    /// The change from another"
try OtherFrames src/atmosphere/harris_priester.rs "if sun == Vector3::ZERO { return f64::NAN; }" ""
# an engine that switches where an interval depends on the period
CASES="1000 0 free engine-by-events,engine-between-events"
try OtherFrames src/events/watching.rs "if self.orbits { mu } else { f64::NAN }" "mu"
CASES="400 0 free"
CASES="240 0 mean"
try OtherFrames src/dsst.rs "seen.from_ground::<StaticTransform>(date, spin).rotation" "{ let _ = (seen, spin); earth.gcrf_to_itrf(date, None).rotation.revert() }"
try OtherFrames src/dsst.rs "if seen.needs_earth() { earth.gcrf_to_itrf(date, None) } else { Spin::IDENTITY };" "Spin::IDENTITY; let _ = earth;"
try OtherFrames src/dsst.rs "|seen| seen.body(body, date)) }" "|_| ephemeris.position(body, moment)) }"
try OtherFrames src/dsst.rs 'self.forces.seen.is_some_and(|seen| !seen.has_orbits())' "false"
try OtherFrames src/dsst.rs "sunlight: Some((light, e, earth)), seen: forces.seen," "sunlight: Some((light, e, earth)), seen: None,"
try OtherFrames src/dsst.rs "drag: Some(drag), seen: forces.seen," "drag: Some(drag), seen: None,"
try OtherFrames src/dsst/surface.rs "|seen| seen.body(Body::Sun, at.date)))" "|_| ephemeris.position(Body::Sun, Moment::new(at.date))))"
try OtherFrames src/dsst.rs "seen.body(Body::Sun, date) == Vector3::ZERO" "false"
try OtherFrames src/dsst/osculating.rs "forces.position(e, *b, moment, date)" "e.position(*b, moment)"
try OtherFrames src/dsst/osculating.rs "let pole = forces.turning().axes(date)[2];" "let pole = crate::math::gradient::Triple::fixed(crate::math::Vector3::PLUS_K);"
CASES="240 0 matrices"
try OtherFrames src/propagation/partials/air.rs "down.rotation.apply(e), Vector3::ZERO" "{ let _ = down; e }, Vector3::ZERO"
try OtherFrames src/propagation/partials/forces.rs "Spin { rotation: ground.down().rotation, ..Spin::IDENTITY }" "Spin { rotation: spin.rotation, ..Spin::IDENTITY }"
try OtherFrames src/propagation/partials/forces.rs "if elsewhere.is_some() { ground.down().position(p) }" "if elsewhere.is_some() { ground.down().rotation.apply(p) }"
try OtherFrames src/propagation/free/varied.rs "let p = Gradient::moved(p, |u| q.apply(u + t.translation), |u| q.apply(u));" "let p = Gradient::moved(p, |u| q.apply(u + t.translation), |u| u);"
CASES="600 2 bodies-forces"
try OtherFrames src/propagation/mod.rs "if dt == 0.0 { return w.at_start(k, t, &y, a); }" "if dt == 0.0 { return w.switch(k, t, &y, a); }"
try OtherFrames src/forces/light.rs "if y.x.is_nan() { return y; }" ""
# points of a rejected step where the air has no density
CASES="1600 0 low"
try OtherFrames src/propagation/ode.rs "if !every_point && problem.may_refuse() {" "if false {"
try OtherFrames src/propagation/ode.rs "if step.k[12..].iter().any(|k| k[..P::CONTROLLED].iter().any(|r| r.is_nan()))" "if step.k[12].iter().any(|r| r.is_nan())"
CASES="800 1 mean"
try OtherFrames src/dsst/osculating.rs "Auxiliary::of(&all).closed().map(|()| all)" "Ok(all)"
# states of satellites with derivatives
CASES="150 states"
m=src/propagation/field/state.rs
try FieldSpacecraftState $m "const SAME_DATE: f64 = 100e-9;" "const SAME_DATE: f64 = 99.999e-9;"
try FieldSpacecraftState $m "if apart.abs() > SAME_DATE" "if apart > SAME_DATE"
try FieldSpacecraftState $m "if frame != other { return Err(Error::new(Orekit::FramesMismatch, [tree.name(frame).into(), tree.name(other).into()])); }" ""
try FieldSpacecraftState $m "transform_boxed::<FieldTransform<T>>(frame, axes, at)" "transform_boxed::<FieldTransform<T>>(axes, frame, at)"
try FieldSpacecraftState $m "if frame == self.frame { return Ok(*self); }" ""
try FieldSpacecraftState $m "rate: rate + rotation.apply(t.rate)" "rate: rotation.apply(rate + t.rate)"
try FieldSpacecraftState $m "acceleration: acceleration + rotation.apply(t.acceleration) }" "acceleration: acceleration + t.acceleration }"
try FieldSpacecraftState $m "Self::Orbit(orbit, _) => orbit.position()," "Self::Orbit(orbit, _) => orbit.place().map(|p| p.position),"
try FieldSpacecraftState $m "if tree.is_inertial(frame) { Ok(Self::Orbit" "if tree.is_inertial(frame) || true { Ok(Self::Orbit"
try FieldSpacecraftState $m "extra: state.extra.map(|e| e.map(|&x| T::ZERO + x))" "extra: state.extra.map(|e| e.map(|&x| T::from(x)))"
try FieldSpacecraftState $m "mass: self.mass.value(), mass_rate: 0.0," "mass: self.mass.value(), mass_rate: self.mass_rate.value(),"
try FieldSpacecraftState $m "if own.len() == other.len()" "if own.len() <= other.len()"
try FieldSpacecraftState $m '(Extra::Other(_), Extra::Numbers(_)) => return Err(Error::unchecked(format!("additional data \"{name}\" are not of the same type"))),' ""
try FieldSpacecraftState $m 'if rates.len() > numbers.len() { return Err(Error::unchecked(format!("additional data \"{name}\" have more rates than numbers"))); }' ""
try FieldSpacecraftState $m "self.attitude.shifted(dt), |x, rate| x + rate * dt)" "self.attitude.shifted(dt), |x, _| x)"
try FieldSpacecraftState $m "mass: later(self.mass, self.mass_rate), mass_rate" "mass: self.mass, mass_rate"
try FieldSpacecraftState $m "FieldTransform::from(-self.path.stamped()?.place)" "FieldTransform::from(self.path.stamped()?.place)"
try FieldSpacecraftState $m "translation: -self.path.position()?" "translation: -self.path.stamped()?.place.position"
try FieldSpacecraftState $m "const DEFAULT_MASS: f64 = 1000.0;" "const DEFAULT_MASS: f64 = 1.0;"
CASES="400 interpolation"
try FieldSpacecraftState $m "if (**a).type_id() == (**b).type_id() => {}" "if (**a).type_id() != (**b).type_id() => {}"
m=src/propagation/field/interpolation.rs
try FieldSpacecraftState $m "if self.parts().count() == 1" "if self.parts().count() == 0"
try FieldSpacecraftState $m ".max().unwrap_or(0)" ".min().unwrap_or(0)"
try FieldSpacecraftState $m "Interpolation { points: self.points(), ..self.rules }" "Interpolation { points: self.points(), threshold: 1e-3 }"
try FieldSpacecraftState $m "None => T::from(DEFAULT_MASS)" "None => T::from(DEFAULT_MASS + 1.0)"
try FieldSpacecraftState $m "s.at().is_after(at)" "!s.at().is_before(at)"
try FieldSpacecraftState $m ".min_by(|a, b| a.at().compare(&b.at()))" ".next()"
try FieldSpacecraftState $m "if *frame == part.frame { orbit } else" "if false { orbit } else"
try FieldSpacecraftState $m "if state.orbit().is_some() { Ok(state) } else { state.checked(tree.plain()) }" "Ok(state)"
try FieldSpacecraftState $m "if state.orbit().is_some() { Ok(state) } else { state.checked(tree.plain()) }" "state.checked(tree.plain())"
try FieldSpacecraftState $m "first.is_compatible(plain)?;" ""
try FieldSpacecraftState $m "s.attitude.in_frame(tree, part.frame)?.stamped" "s.attitude.stamped"
try FieldSpacecraftState $m "|s| s.attitude.stamped.at.date)" "|s| s.at().date)"
try FieldSpacecraftState $m "&& !tree.plain().is_inertial(part.frame)" "&& samples.is_empty()"
# propagators with derivatives
CASES=60
m=src/propagation/field/kepler.rs
try FieldPropagator $m "at.since_epoch(epoch).addendum()" "at.since(&orbit.at).addendum()"
try FieldPropagator $m "orbit.elements().with_angle(Anomaly::Mean)" "Some(orbit.elements())"
try FieldPropagator $m "orbit.at, mu))" "orbit.at, orbit.mu))"
try FieldPropagator $m "Ok(FieldState { path, mass_rate: T::ZERO, ..state.clone() })" "Ok(FieldState { path, ..state.clone() })"
try FieldPropagator $m "FieldSpans::always((path.clone(), state.mass));" "FieldSpans::always((state.path.clone(), state.mass));"
try FieldPropagator $m "if forward { self.spans.change_after(state.path.at(), new, false); }" "if true { self.spans.change_after(state.path.at(), new, false); }"
m=src/propagation/field/common.rs
try FieldPropagator $m "if self.is_computed(new.name()) || taken" "if taken"
try FieldPropagator $m "|| taken.iter().any(|name| &**name == new.name())" ""
try FieldPropagator $m "!self.is_computed(name) && !taken.contains(name)" "!taken.contains(name)"
try FieldPropagator $m "if p.waits(&state) => waiting.push(*one)," "if p.waits(&state) => {}"
try FieldPropagator $m "if waiting.len() == left.len() { break; }" "break;"
try FieldPropagator $m "at.since(&self.start).value() >= 0.0;" "true;"
try FieldPropagator $m "spans.change_after(at, thing.clone(), false);" ""
m=src/propagation/field/state.rs
try FieldPropagator $m "self.0.retain(|n| n.0 != name);" ""
m=src/propagation/field/formula.rs
try FieldPropagator $m "if F::ASKS_FORMER { self.initial()?; }" ""
try FieldPropagator $m "let forward = !target.is_before(&start);" "let forward = target.is_after(&start);"
try FieldPropagator $m "if let Some(watch) = &mut watch { watch.begin(&from, target)?; }" ""
try FieldPropagator $m "let gone = if begun { Ok(()) }" "let gone = if false { Ok(()) }"
try FieldPropagator $m "if to.at() != *target { return" "if to.at().date != target.date { return"
try FieldPropagator $m "from = Rc::new(self.state(&new.at())?);" "from = new;"
try FieldPropagator $m "let end = self.state(&end.at())?;" "let end = (*end).clone();"
try FieldPropagator $m "            self.common.start = end.at();" "            self.common.start = *target;"
try FieldPropagator $m "if b.is_before(&a) { [b, a] } else { [a, b] }" "[a, b]"
try FieldPropagator $m "part.common.provided = self.common.provided.clone();" ""
try FieldPropagator src/propagation/events.rs "if !at.0.serves(pending.t) { track.give_up(&at); return Err(Lost::internal(at.0)); }" ""
try FieldPropagator $m "(&self.failed, &here.0) { self.failed = self.show(state).err(); }" "(&self.failed, &here.0) { _ = state; }"
try FieldPropagator $m "ends: [&self.from, state], forward" "ends: [state, state], forward"
try FieldPropagator $m "        self.last[0] = start;" ""
try FieldPropagator $m "self.original.as_deref().unwrap_or(&self.common).initial.frame()" "self.common.initial.frame()"
m=src/propagation/field/steps.rs
try FieldPropagator $m "Real::abs(seconds)" "seconds"
try FieldPropagator $m "while forward != next.is_after(&end)" "while next.is_before(&end) == forward"
try FieldPropagator $m "next = next.shifted_by(seconds);" "next = last.at().shifted_by(seconds);"
try FieldPropagator $m "if let Some(last) = &self.last { self.handler.step(last)?; }" ""
try FieldPropagator $m "if !self.goes_on { self.states.clear(); }" "self.states.clear();"
m=src/propagation/field/laws.rs
try FieldPropagator $m "rate: self.offset.apply_to(rate)" "rate"
try FieldPropagator $m "FieldTurn { rotation: rotation.turned_by(self.offset)" "FieldTurn { rotation: FieldRotation::fixed(self.offset).compose(rotation, Convention::VectorOperator)"
try FieldPropagator $m "axes, Convention::FrameTransform).turned_by(self.offset)" "axes, Convention::FrameTransform)"
try FieldPropagator $m "if tree.plain().is_inertial(self.inertial) { Ok(()) }" "if true { Ok(()) }"
m=src/propagation/field/stored.rs
try FieldPropagator $m "let attitude = law.attitude(tree, &state.path, at, state.frame())?;" "let attitude = law.attitude(tree, &state.path, &state.at(), state.frame())?;"
try FieldPropagator $m "[first.at(), last.at()], first.frame()" "[last.at(), first.at()], first.frame()"
try FieldPropagator $m "states.sort_by(|a, b| a.at().compare(&b.at()));" ""
try FieldPropagator $m "if how.points() > states.len() {" "if false {"
try FieldPropagator $m "FieldPath::Free(_) => Err(Orekit::UndefinedOrbit.into())" "path => Ok(path)"
m=src/propagation/field/events.rs
try FieldPropagator $m "Answer::Restart => (Action::ResetDerivatives, None)" "Answer::Restart => (Action::Continue, None)"
try FieldPropagator $m "(d.rules(), d.threshold))" "(d.rules(), T::from(d.threshold.value())))"
# their detectors
CASES="104 values"
m=src/propagation/field/measures.rs
try FieldDetector $m "since(*k + 1) > until(*k)" "since(*k + 1) >= 0.0"
try FieldDetector $m "since(*k - 1) < until(*k)" "since(*k - 1) < 0.0"
try FieldDetector $m "(*k + self.first).is_multiple_of(2)" "k.is_multiple_of(2)"
try FieldDetector $m "[T::from(PI), T::ZERO, T::ZERO]" "[between, T::ZERO, T::ZERO]"
try FieldDetector $m "|a| elevation + a.at(elevation.value())" "|a| T::from(a.at(elevation.value())) + elevation.value()"
try FieldDetector $m "if longitude < 0.0 { longitude + TAU }" "if longitude < 0.0 { longitude }"
try FieldDetector $m "d: d.part() };" "d: d.part() * 2.0 };"
try FieldDetector $m "shift: part(T::ZERO, T::ONE)" "shift: part(T::ZERO, T::ZERO)"
try FieldDetector $m "shift: part(T::ZERO, T::ONE)" "shift: part(at.shift, T::ONE)"
try FieldDetector $m "if b < a { Self::from_to([b, a]) } else" "if false { Self::from_to([b, a]) } else"
try FieldDetector $m "Self::from_to(span.dates())" "{ let [a, b] = span.dates(); Self::between(a, b) }"
try FieldDetector $m "let normal = normal.normalize();" ""
try FieldDetector $m "altitude - limit.value() + limit.addendum()" "altitude - limit"
try FieldDetector $m "normalize_angle(y.atan2(x), T::from(limit)) - limit" "y.atan2(x) - limit"
try FieldDetector $m "g.value().abs() < 0.5 * PI" "g.value().abs() < 0.51 * PI"
try FieldDetector $m "Ok((x - from) * (-x + to) * sign)" "Ok((x - from) * (-x + to))"
try FieldDetector $m "(fast::min(from, to), fast::max(from, to))" "(fast::min(from, to), to)"
try FieldDetector $m "Ok(lesser(s.at().since_epoch(from), -s.at().since_epoch(to)))" "Ok(greater(s.at().since_epoch(from), -s.at().since_epoch(to)))"
try FieldDetector $m "mask.elevation(look.azimuth.value())" "mask.elevation(-look.azimuth.value())"
try FieldDetector $m "umbra { between - limb + light }" "umbra { between - limb }"
try FieldDetector $m "if along.value() >= 0.0 { p.norm() / radius }" "if along.value() >= 0.0 { p.norm() / radius - 1.0 }"
try FieldDetector $m "(-sun.angle(place.position.cross(place.velocity)) + FRAC_PI_2)" "(-T::from(sun.angle(place.position.cross(place.velocity)).value()) + FRAC_PI_2)"
try FieldDetector $m "(other.position - p).dot(other.velocity - v)" "(other.position - p).dot(-v)"
try FieldDetector $m "orbit.is_elliptical() => fast::min(*limit, share * orbit.period().value())" "orbit.is_elliptical() => share * orbit.period().value()"
try FieldDetector $m ".abs() + gap / 2.0" ".abs() + gap"
try FieldDetector $m "elevation >= *upper {" "elevation > 2.0 * *upper {"
try FieldDetector $m "strictest.1 = strictest.1.min(d.max_calls);" "strictest.1 = d.max_calls;"
try FieldDetector $m "Memory::Dates(dates.first)" "Memory::Dates(0)"
try FieldDetector $m "if up.value() >= down.value() { greater(a, b) }" "if up.value() < down.value() { greater(a, b) }"
try FieldDetector $m "history.restart_towards(forward); *before = f64::NAN;" ""
try FieldDetector $m "for p in &mut self.parts { p.restart(forward); }" ""
try FieldDetector $m "Shape::Positive => greater(T::from(f64::MIN_POSITIVE), greater(-g, g))" "Shape::Positive => greater(-g, g)"
CASES="104 events"
try FieldDetector $m "Some(state.shifted_by(-if increasing { *up } else { *down })?)" "Some(state.shifted_by(if increasing { *up } else { *down })?)"
try FieldDetector $m "=> (None, *increasing)," "=> (None, !*increasing),"
try FieldDetector $m "(None, (history.current() == Shape::Same) == increasing)" "(None, increasing)"
try FieldDetector $m "Ok((further.or(moved), increasing))" "Ok((moved.or(further), increasing))"
m=src/propagation/field/events.rs
try FieldDetector $m "for live in &mut self.live { live.restart(forward); }" ""
try FieldDetector src/propagation/field/formula.rs "watch.restart(!target.is_before(&new.at()));" "watch.restart(forward);"
try FieldDetector src/propagation/field/formula.rs "let forward = self.to.since(&at.0).value() >= 0.0;" "let forward = self.forward;"
m=src/events/live.rs
try FieldDetector $m "self.changes.make_contiguous().reverse();" ""
try FieldDetector $m "self.changes.resize(PLACES, (Some(first), Shape::Unset));" ""
unset CASES
CASES=40
m=src/propagation/field/ode.rs
try FieldNumericalPropagator $m "if forward { ulp } else { -ulp }" "ulp"
try FieldNumericalPropagator $m "let early = theta.value() <= 0.5;" "let early = theta.value() < 0.75;"
try FieldNumericalPropagator $m "let f2 = f1 * theta;" "let f2 = theta * f1 * 1.0000000000000002;"
try FieldNumericalPropagator $m "let middle = s * (theta * 6.0 - four);" "let middle = s * (-four + theta * 6.0) * 1.0000000000000002;"
try FieldNumericalPropagator $m "d[1][0] = d[1][0] + 1.0;" ""
try FieldNumericalPropagator $m "1000.0 * (largest.next_up() - largest)" "0.0 * (largest.next_up() - largest)"
try FieldNumericalPropagator $m "if past_end(here.t + next) { end - here.t } else { next };" "if past_end(here.t + next) { T::from((end - here.t).value()) } else { next };"
try FieldNumericalPropagator $m "if error < 1.0 { break (h, slopes, y, error); }" "if error < 0.5 { break (h, slopes, y, error); }"
try FieldNumericalPropagator $m "T::from(0.9) * pow(error, -1.0 / 8.0)" "T::from(0.9) * pow(error, -1.0 / 7.0)"
try FieldNumericalPropagator $m "Method::RungeKutta4(_) => next = h," "Method::RungeKutta4(_) => {}"
CASES="100 seed=8"
try FieldNumericalPropagator $m "{ -T::from(h.abs()) }" "{ T::from(-h.abs()) }"
CASES=40
try FieldNumericalPropagator $m "if past_end(here.t + next) { next = end - here.t; }" ""
try FieldNumericalPropagator $m "problem.step(&part.part(part.from.clone(), stop.clone()), forward, true)?;" "problem.step(&part.part(part.from.clone(), stop.clone()), forward, false)?;"
try FieldNumericalPropagator $m "problem.restart(&here, (end - here.t).value() >= 0.0)?;" "problem.restart(&here, forward)?;"
try FieldNumericalPropagator $m "if given != control.absolute.len() ||" "if"
try FieldNumericalPropagator $m "let den = e1 + 0.01 * e2;" "let den = e1 + 0.02 * e2;"
try FieldNumericalPropagator $m "1.0e-12 * start.t.value().abs()" "1.0e-2 * start.t.value().abs()"
try FieldNumericalPropagator $m "pow(0.01 / largest, 1.0 / 8.0)" "pow(0.01 / largest, 1.0 / 7.0)"
try FieldNumericalPropagator $m "T::from(n) / T::from(d)" "T::from(n / d)"
try FieldNumericalPropagator $m "d[j][s] = T::from(n) / q;" "d[j][s] = T::from(n) / T::from(q);"
m=src/propagation/field/numerical.rs
try FieldNumericalPropagator $m "if self.centered { T::from(mu.value()) } else { mu }" "mu"
try FieldNumericalPropagator $m "let room = if event { self.equations.len() } else { self.count() };" "let room = self.count();"
try FieldNumericalPropagator $m "let many = if event { e.count() } else { more.len() };" "let many = e.count();"
try FieldNumericalPropagator $m "Some(r) => FieldOrbit::with_rates(elements, std::array::from_fn(|i| r[i]), at, mu)" "Some(_) => FieldOrbit::new(elements, at, mu)"
try FieldNumericalPropagator $m "acceleration: rates.map_or(Triple::ZERO, |r| triple(&r[3..]))" "acceleration: Triple::ZERO"
try FieldNumericalPropagator $m "mass_rate: flow" "mass_rate: T::ZERO"
try FieldNumericalPropagator $m "if q.value() > 0.0 { return Err(Error::new(Orekit::PositiveFlowRate, [q.value().into()])); }" ""
try FieldNumericalPropagator $m "if mass.value() <= 0.0 { return Err(Error::new(Orekit::NotPositiveSpacecraftMass, [mass.value().into()])); }" ""
try FieldNumericalPropagator $m "if self.centered && self.mu.value() > 0.0 {" "if self.centered {"
try FieldNumericalPropagator $m "self.model.mu = state.orbit().ok_or(Orekit::UndefinedOrbit)?.mu;" "if let Some(o) = state.orbit() { self.model.mu = o.mu; }"
try FieldNumericalPropagator $m "if self.goes_on { self.reset(&state)?; self.osculating = self.model.short; }" "self.reset(&state)?;"
try FieldNumericalPropagator $m "if let Some((t, g)) = self.seen[event] && t == at.t.value() { return Ok(g); }" ""
try FieldNumericalPropagator $m "        self.seen.fill(None);" ""
try FieldNumericalPropagator $m "if passed >= waiting.len() { break; }" "break;"
try FieldNumericalPropagator $m "for (rate, more) in rates.iter_mut().zip(main.into_iter().flatten()) { *rate = *rate + more; }" ""
try FieldNumericalPropagator $m "|| self.model.forces.iter().any(|f| f.needs_spin());" ";"
try FieldNumericalPropagator $m "if last { steps.last(&leg) } else { steps.step(&leg) }" "steps.step(&leg)"
try FieldNumericalPropagator $m "let at = if target.since(&reference).value() == last.t.value() { *target }" "let at = if false { *target }"
try FieldNumericalPropagator $m "let end = if target.since(reference).value() == to.value() { *target }" "let end = if false { *target }"
try FieldNumericalPropagator $m "if to.value() < from.value() { [end, start] } else { [start, end] }" "[start, end]"
try FieldNumericalPropagator $m "for live in &mut self.live { live.restart(forward); }" ""
try FieldNumericalPropagator $m "let initial = self.common.first()?;" "let initial = self.common.initial.clone();"
try FieldNumericalPropagator $m "rotation: law.rotation(tree, &path, &at, frame)?" "rotation: law.attitude(tree, &path, &at, frame)?.stamped.turn.rotation"
m=src/propagation/field/steps.rs
try FieldNumericalPropagator $m "self.all.iter_mut().try_for_each(|h| h.1.last(step))" "{ self.step(step)?; self.finish(step.current()?) }"
m=src/propagation/field/integrated.rs
try FieldNumericalPropagator $m "const BEYOND: f64 = 1.0;" "const BEYOND: f64 = 0.0;"
try FieldNumericalPropagator $m "if self.locate(t, &self.steps[low]) <= 0 { return found(low); }" "if self.locate(t, &self.steps[low]) < 0 { return found(low); }"
try FieldNumericalPropagator $m "let k = self.index.get();" "let k = usize::midpoint(low, high);"
try FieldNumericalPropagator $m "let date = if at.since(&self.reference).value() == point.t.value() { *at }" "let date = if false { *at }"
try FieldNumericalPropagator $m "self.steps.at(at.since(&self.start))" "self.steps.at(at.since(&self.reference))"
m=src/propagation/field/forces.rs
try FieldNumericalPropagator $m "z * (five - 3.0)" "z * (five - 1.0)"
try FieldNumericalPropagator $m "Self::LargestComponent => greater(x, greater(y, z))" "Self::LargestComponent => greater(y, z)"
try FieldNumericalPropagator $m "if now == 0.0 { now =" "if false { now ="
try FieldNumericalPropagator $m "change(at.date, increasing == forward)" "change(at.date, increasing)"
try FieldNumericalPropagator $m "all.extend(super::measures::corners(&segments.dates()));" "let _ = segments.dates();"
try FieldNumericalPropagator $m "let sign = if forward { T::ONE } else { -T::ONE };" "let sign = T::ONE;"
try FieldNumericalPropagator $m "mass, mass_rate: T::ZERO, extra" "mass, mass_rate: old.mass_rate, extra"
m=src/propagation/maneuvers.rs
try FieldNumericalPropagator $m "Some(c) if c.0 == date => c.1 = on, _ => self.changes.insert(i, (date, on))" "Some(c) if c.0 == date => c.1 = on, _ => { let _ = i; self.changes.push((date, on)) }"
m=src/propagation/field/numerical.rs
try FieldNumericalPropagator $m "frame: *frame, reference: *reference, start," "frame: self.frame(), reference: *reference, start,"
try FieldNumericalPropagator $m "self.frozen.set(!spin);" ""

# Motion around a flattened body with derivatives
unset CASES
m=src/propagation/field/zonal.rs
try FieldZonalPropagator $m "&Zonal { mu: mu.value(), ..*field }, m2.value())?" "field, m2.value())?"
try FieldZonalPropagator $m "let mean = if is_mean { orbit.clone() }" "let mean = if true { orbit.clone() }"
try FieldZonalPropagator $m "FieldPath::Orbit(orbit.convert(M::VARIABLES)?, *frame)" "FieldPath::Orbit(orbit.clone(), *frame)"
try FieldZonalPropagator $m "settle(M::NAME, osculating, 1.0e-13" "settle(M::NAME, osculating, 1.0e-12"
try FieldZonalPropagator $m "osculating, field.radius" "osculating, 0.0"
try FieldZonalPropagator $m "((x.hypot(y) + 1.0) * tolerance)" "(x.hypot(y) * tolerance)"
try FieldZonalPropagator $m "gaps[5] = normalize_angle(gaps[5], T::ZERO);" ""
try FieldZonalPropagator $m "values: now }, osculating.at, osculating.mu)" "values: now }, osculating.at, mu)"
try FieldZonalPropagator $m "&state.path, state.mass, false)?;" "&state.path, state.mass, true)?;"
try FieldZonalPropagator $m "if forward { self.spans.change_after(state.path.at(), new, false); }" "if true { self.spans.change_after(state.path.at(), new, false); }"
m=src/propagation/field/eckstein_hechler.rs
try FieldZonalPropagator $m "const TRIES: u32 = 100;" "const TRIES: u32 = 3;"
try FieldZonalPropagator $m "s2.value() < 1.0e-10" "s2.value() < 0.0"
try FieldZonalPropagator $m "(s2.value() - 4.0 / 5.0).abs() < 1.0e-3" "(s2.value() - 4.0 / 5.0).abs() < 1.0e-9"
try FieldZonalPropagator $m ".value();
        if e > 0.1" ".value();
        if e > 0.2"
try FieldZonalPropagator $m "let g2 = power * c20;" "let g2 = q * (q * c20);"
try FieldZonalPropagator $m "rdpom = g2 * -0.75 * (s2 * -5.0 + 4.0)" "rdpom = g2 * (s2 * -5.0 + 4.0) * -0.75"
try FieldZonalPropagator $m "n: (mu / a).sqrt() / a," "n: T::from(mu.value() / a.value()).sqrt() / a,"
try FieldZonalPropagator $m "let s6 = s2 * s4;" "let s6 = s2 * s2 * s2;"
try FieldZonalPropagator $m "T::whole(n.v), T::from(PI))" "T::whole(n.v), T::ZERO)"
try FieldZonalPropagator $m "d: (rate * self.n).part(), dd" "d: T::Part::ZERO, dd"
try FieldZonalPropagator $m "Derivative2 { v: eym.v - eps2.part(), ..eym }" "eym"
try FieldZonalPropagator $m "position: part(|x| x.v), velocity: part(|x| x.d), acceleration: part(|x| x.dd)" "position: part(|x| x.v), velocity: part(|x| x.d), acceleration: part(|x| x.d)"
try FieldZonalPropagator $m "shift.v.value().abs() <= 1.0e-12" "shift.v.value().abs() <= 1.0e-6"
try FieldZonalPropagator $m "let f12 = f1 * 2.0;" "let f12 = f1 + f1 * 1.5;"
try FieldZonalPropagator $m "FieldOrbit::from_place(Variables::Cartesian, self.place(at)?, *at, mu)" "FieldOrbit::from_place(Variables::Cartesian, self.place(at)?, *at, self.mean.mu)"
m=src/propagation/field/brouwer_lyddane.rs
try FieldZonalPropagator $m "(osculating: Variables) -> Variables { osculating }" "(_: Variables) -> Variables { Self::VARIABLES }"
try FieldZonalPropagator $m "const TRIES: u32 = 200;" "const TRIES: u32 = 3;"
try FieldZonalPropagator $m "for i in 0..=12 {" "for i in 0..=11 {"
try FieldZonalPropagator $m "xb * -f64::from(1 << i)" "xb * -f64::from(2 * i)"
try FieldZonalPropagator $m "e.value() >= 1.0" "e.value() >= 0.9"
try FieldZonalPropagator $m "let t8 = n + (one + n).inverse();" "let t8 = n + one / (one + n) * 1.0000000000000002;"
try FieldZonalPropagator $m "if self.i_long[0].value().is_finite()" "if true"
try FieldZonalPropagator $m "ep.v.value() <= 0.0" "ep.v.value() <= -1.0"
try FieldZonalPropagator $m "drag: [coef * a, coef * e * n2]" "drag: [coef * a, coef * (e * n2)]"
try FieldZonalPropagator $m "T::whole((dt_m2 * 2.0).v))" "T::whole(dt_m2.v))"
try FieldZonalPropagator $m "g_rate * n0);" "g_rate);"
try FieldZonalPropagator $m "Anomaly::True)?, turns)" "Anomaly::True)?, T::ZERO)"
try FieldZonalPropagator $m "let cube = p1.square() * p1;" "let cube = p1.square() * (ecf * 1.0000000000000002 + 1.0);"
try FieldZonalPropagator $m "Ok([ap + a2, (de.square() + dl.square()).sqrt(), i, z - l - h, h, l])" "Ok([ap + a2, de.hypot(dl), i, z - l - h, h, l])"
try FieldZonalPropagator $m "z - l - h, h, l])" "z - h - l, h, l])"
try FieldZonalPropagator $m "elements.map(|x| T::whole(x.d)), *at, mu)" "elements.map(|x| T::whole(x.d)), *at, self.mean.mu)"

# Two-line elements with derivatives
m=src/tle/field.rs
try FieldTlePropagator $m "map(|x| normalize_angle(x, T::from(PI)))" "map(|x| normalize_angle(x, T::ZERO))"
try FieldTlePropagator $m ".value() >= 1.0 / 6.4" ".value() >= 1.0 / 6.0"
try FieldTlePropagator $m "perigee.value() < 156.0" "perigee.value() < 98.0"
try FieldTlePropagator $m "s4 = if perigee.value() <= 98.0 { T::from(20.0) } else { perigee - 78.0 };" "s4 = perigee - 78.0;"
try FieldTlePropagator $m "coef / Scalar::pow(psisq, 3.5)" "coef / (psisq * psisq * psisq * psisq.sqrt())"
try FieldTlePropagator $m "perigee.value() < 220.0" "perigee.value() < 160.0"
try FieldTlePropagator $m "e.value() <= 1e-4" "e.value() <= 1e-3"
try FieldTlePropagator $m "+ temp3 * 2.0 * (-(theta2 * 7.0) + 3.0)) * cosi0" "+ temp3 * (2.0 * 1.0000000000000002) * (-(theta2 * 7.0) + 3.0)) * cosi0"
try FieldTlePropagator $m "let mut tempe = bstar * c.c4 * t;" "let mut tempe = tle.bstar * c.c4 * t;"
try FieldTlePropagator $m "tempe = tempe + bstar * h.c5" "tempe = tempe + tle.bstar * h.c5"
try FieldTlePropagator $m "let em = em - bstar * c.c4 * t;" "let em = em - tle.bstar * c.c4 * t;"
try FieldTlePropagator $m "if e.value() < 1e-6 { e = T::from(1e-6); }" ""
try FieldTlePropagator $m "tfour * (h.t4 + t * h.t5)" "tfour * h.t4 + tfour * t * h.t5"
try FieldTlePropagator $m "e.value() > MAX_E" "e.value() > 1.0"
try FieldTlePropagator $m "f.value().abs() < 1e-12" "f.value().abs() < 1e-9"
try FieldTlePropagator $m "if j == 0 && delta.value() > limit.value() { delta = limit; }" "if j == 0 && delta.value() > 10.0 { delta = limit; }"
try FieldTlePropagator $m "else { delta = f / (fdot + esin * 0.5 * delta); }" "else { delta = f / fdot; }"
try FieldTlePropagator $m "acceleration: Triple::ZERO })" "acceleration: Triple([rk, rk, rk]) })"
try FieldTlePropagator $m "let flat = tle.i.value() < (T::from(PI) / 60.0).value();" "let flat = false;"
try FieldTlePropagator $m "ssg = ssg + sgh - if flat { T::ZERO } else { cosi0 / sini0 * sh };" "ssg = ssg + sgh - if flat { T::ZERO } else { cosi0 * sh / sini0 };"
try FieldTlePropagator $m "(0.00826..=0.00924).contains(&n) && tle.e.value() >= 0.5" "(0.00826..=0.00924).contains(&n) && tle.e.value() >= 0.7"
try FieldTlePropagator $m "n > 0.0034906585" "n > 0.0045"
try FieldTlePropagator $m "xinc.value().abs() >= 0.2" "xinc.value().abs() >= 0.1"
try FieldTlePropagator $m "let xinc = normalize_angle(xinc, T::ZERO);" ""
try FieldTlePropagator $m "atan2(betdp) - xnode, T::ZERO)" "atan2(betdp) - xnode, T::from(PI))"
try FieldTlePropagator $m "time = time + dt;" "time = T::from(time.value() + dt);"
try FieldTlePropagator $m "let left = (t - time).value();" "let left = t.value() - time.value();"
try FieldTlePropagator $m "tle.pa + c.omgdot * time" "tle.pa + c.omgdot * t"
try FieldTlePropagator $m "k[3] == 0.0 { sum }" "k[3] == 1.0 { sum }"
try FieldTlePropagator $m "(e - 0.64) * 0.440" "(e - 0.64) * 0.4400001"
m=src/propagation/field/tle.rs
try FieldTlePropagator $m "former.tle().bstar)?, tree.plain().utc(), former.is_deep_space())" "former.tle().bstar)?, tree.plain().utc(), false)"
try FieldTlePropagator $m "above(orbit, Tle::RADIUS)?;" "above(orbit, 0.0)?;"
try FieldTlePropagator $m "path.stamped_in(tree, teme)?" "path.stamped_in(tree, path.frame())?"
try FieldTlePropagator $m "Self::from_orbit(mean, T::ZERO)" "Self::from_orbit(mean, bstar)"
try FieldTlePropagator $m "bstar: T::from(bstar.value())," "bstar,"
try FieldTlePropagator $m "if forward { self.spans.change_after(state.path.at(), new, false); }" "if true { self.spans.change_after(state.path.at(), new, false); }"
try FieldTlePropagator $m "Ok(self.spans.at(at).1)" "Ok(self.spans.values().next().expect(\"one\").1)"
try FieldTlePropagator $m "osculating(&model, &at, bstar)?, teme)?" "osculating(&model, &at, T::from(bstar.value()))?, teme)?"

# Intelsat's elements with derivatives
m=src/propagation/field/intelsat.rs
try FieldIntelsatPropagator $m "/ 86400.0;" "* (1.0 / 86400.0);"
try FieldIntelsatPropagator $m "at.since(&self.at).part()" "T::from(at.since(&self.at).value()).part()"
try FieldIntelsatPropagator $m "t.times(rate.part()).to_radians()" "t.to_radians().times(rate.part())"
try FieldIntelsatPropagator $m "s * plus(t.times(s1.part()), s0)" "s * plus(t.times(s1.part()), s1)"
try FieldIntelsatPropagator $m "((lat_c * lat_c - lat_s * lat_s) * 0.5)" "((lat_c - lat_s) * (lat_c + lat_s) * 0.5)"
try FieldIntelsatPropagator $m "m0) + cosine + sine + twice" "m0) + (cosine + sine) + twice"
try FieldIntelsatPropagator $m "((rate - m1) * 3.0)" "(rate * 3.0)"
try FieldIntelsatPropagator $m "r * c_lat * s_lon" "r * (c_lat * s_lon)"
try FieldIntelsatPropagator $m "velocity: part(|x| x.d), acceleration: part(|x| x.dd)" "velocity: part(|x| x.d), acceleration: part(|x| x.d)"
try FieldIntelsatPropagator $m "Ok(self.mass) }" "Ok(self.mass * 1.0000000000000002) }"

# Navigation satellites with derivatives
m=src/propagation/field/gnss.rs
try FieldGnssPropagator $m "tree.steps::<FullTransform>(fixed, frame, date)" "tree.steps::<FullTransform>(fixed, fixed, date)"
try FieldGnssPropagator $m "let known = |c: T| T::Part::from(c.value());" "let known = |c: T| c.part();"
try FieldGnssPropagator $m "let size = Real::abs(a);" "let size = a;"
try FieldGnssPropagator $m "t.times(dn_rate * 0.5)" "t.times(dn_rate)"
try FieldGnssPropagator $m "(size.inverse() * mu).sqrt()" "(mu / size).sqrt()"
try FieldGnssPropagator $m "plus(t.times(a_rate), a) + radius_wave" "plus(t.times(a_rate) + radius_wave, a)"
try FieldGnssPropagator $m "x * cn - y * sn * ci" "x * cn - y * ci * sn"
try FieldGnssPropagator $m "velocity: part(|x| x.d), acceleration: part(|x| x.dd)" "velocity: part(|x| x.d), acceleration: part(|x| x.d)"
try FieldGnssPropagator $m "while t.value() > 0.5 * cycle { t = t - cycle; }" "while t.value() > cycle { t = t - cycle; }"
try FieldGnssPropagator $m "while t.value() < -0.5 * cycle { t = t + cycle; }" "while t.value() < -cycle { t = t + cycle; }"
try FieldGnssPropagator $m "&frozen.from_earth(tree.plain(), *frame, fixed, self.toe.date)" "&frozen.from_earth(tree.plain(), *frame, fixed, orbit.at.date)"
try FieldGnssPropagator $m "(elements[0] * (-elements[1] + 1.0)).value() < 0.0" "elements[0].value() < -1.0e30"
try FieldGnssPropagator $m "const NEAR: [f64; 2] = [1.0e-6, 1.0e-9];" "const NEAR: [f64; 2] = [1.0e-3, 1.0e-6];"
try FieldGnssPropagator $m "Ok(Self { mu: orbit.mu, elements, ..*self })" "Ok(Self { elements, ..*self })"
try FieldGnssPropagator $m "c2 * uc + s2 * us" "s2 * us + c2 * uc * 1.0000000000000002"
try FieldGnssPropagator $m "latitude - x, node" "u - x, node"
try FieldGnssPropagator $m "Variables::Keplerian(Anomaly::Eccentric), place" "Variables::Keplerian(Anomaly::True), place"
try FieldGnssPropagator $m "self.mass = state.mass;" ""
try FieldGnssPropagator $m "const MASS_OF_FIRST: bool = true;" ""
try FieldGnssPropagator $m "self.reset(tree, law, state).map(Some)" "self.reset(tree, law, state).map(|_| None)"
try FieldGnssPropagator $m "state.path.frame(), fixed, law, state.mass)" "state.path.frame(), fixed, law, T::from(DEFAULT_MASS))"

# Covariances with derivatives between frames and dates
CASES="400"
m=src/covariance/field.rs
try FieldCovarianceFrames $m "(At(a, variables), _) if !inertial(a) && variables != Cartesian => return Err(no_elements(variables))," ""
try FieldCovarianceFrames $m "(At(a, _), At(b, _)) if a == b => (*covariance, from)," ""
try FieldCovarianceFrames $m "let variables = if inertial(b) { variables } else { Cartesian };" "let variables = Cartesian;"
try FieldCovarianceFrames $m "(between(covariance, a, home)?, home)" "(*covariance, a)"
try FieldCovarianceFrames $m "let at = if inertial(b) { b } else { home };" "let at = home;"
try FieldCovarianceFrames $m "into(axes, at)?.inverse().kinematic()" "into(axes, at)?.kinematic()"
try FieldCovarianceFrames $m "(Local(a), Local(b)) if a == b => (*covariance, to)," ""
try FieldCovarianceFrames $m "about && tree.plain().is_inertial(frame)" "about && frame == home"
try FieldCovarianceFrames $m "&later, home, there, about)" "orbit, home, there, about)"
try FieldCovarianceFrames $m "known(orbit.mu.part())" "FieldGradient::from(orbit.mu.value())"
try FieldCovarianceFrames $m "shifted_by(known(dt.part()))" "shifted_by(FieldGradient::from(dt.value()))"
try FieldCovarianceFrames $m "if let Some(kind) = variables.angle() { values[5] = orbit.angle(kind)?; }" ""
unset CASES

# Mean elements with derivatives
CASES=20
m=src/propagation/field/dsst.rs
try FieldDsstPropagator $m "if let Some(k) = self.dates.iter().position(|d| *d == at) { self.terms[k] = terms; return; }" ""
try FieldDsstPropagator $m "self.dates.partition_point(|d| d.is_before_or_equal_to(&at))" "self.dates.len()"
try FieldDsstPropagator $m "e, ..Auxiliary::new([a, k, h, q, p, longitude])" "..Auxiliary::new([a, k, h, q, p, longitude])"
try FieldDsstPropagator $m "body.unwrap_or(frame), frame, at, false)?;" "frame, frame, at, false)?;"
try FieldDsstPropagator $m "MeanForce::Body(..) | MeanForce::Drag(_) | MeanForce::Light(..) if self.work.is_some() => None," ""
try FieldDsstPropagator $m "axes(tree, body.unwrap_or(frame), frame, at, false)?[2])" "axes(tree, frame, frame, at, false)?[2])"
try FieldDsstPropagator $m "j2_squared(x, own, field" "j2_squared(x, mu, field"
try FieldDsstPropagator $m "t.rates(x, T::from(*gm), T::from(mu)," "t.rates(x, T::from(*gm), T::from(own),"
try FieldDsstPropagator $m "slot.angle = Angle::True(2);" "slot.angle = Angle::Eccentric;"
try FieldDsstPropagator $m "if first.is_before_or_equal_to(&last) {" "if true {"
try FieldDsstPropagator $m "d.since(&at)).collect();" "T::from(d.since(&at).value())).collect();"
try FieldDsstPropagator $m "let now = t.angles();" "let now = old.clone();"
try FieldDsstPropagator $m "let theta = turn(&auxiliary(orbit)?, axes(tree, *body, frame, &at, false)?);" "let theta = T::from(turn(&auxiliary(orbit)?, axes(tree, *body, frame, &at, false)?).value());"
try FieldDsstPropagator $m "if short { self.renew_all(tree, law, std::slice::from_ref(initial))?; }" ""
try FieldDsstPropagator $m "SEARCH.tolerance, SEARCH.limit" "1.0e-9, SEARCH.limit"
try FieldDsstPropagator $m "path: FieldPath::Orbit(mean.clone(), frame), mass" "path: FieldPath::Orbit(orbit.clone(), frame), mass"
try FieldDsstPropagator $m "used: self.used.clone(), mu: self.mu" "used: RefCell::default(), mu: self.mu"
try FieldDsstPropagator $m "[self.mu, orbit.mu.value()]" "[orbit.mu.value(), self.mu]"
try FieldDsstPropagator $m "self.add(tree, &self.used.borrow(), orbit, frame, y)" "{ let now: Vec<_> = self.forces.iter().map(|f| f.borrow().terms.clone()).collect(); self.add(tree, &now, orbit, frame, y) }"
try FieldDsstPropagator $m "new.set_attraction(T::from(mu));" ""
m=src/propagation/field/numerical.rs
try FieldDsstPropagator $m "{ self.reset(&state)?; self.osculating = self.model.short; }" "{ self.reset(&state)?; }"
try FieldDsstPropagator $m "{ new = averaging.mean_of(self.tree, &*self.common.law, &new)?; }" "{ let _ = averaging; new.mass_rate = T::ZERO; }"
try FieldDsstPropagator $m "averaging.renew(self.tree, &*self.common.law, &states)" "averaging.renew(self.tree, &*self.common.law, &states[2..])"
try FieldDsstPropagator $m "self.model.told(self.tree, &*self.common.law, !self.frozen.get()" "self.model.state(self.tree, &*self.common.law, !self.frozen.get()"
try FieldDsstPropagator $m "self.bare(false, true, (point.t" "self.bare(false, false, (point.t"
try FieldDsstPropagator src/propagation/field/integrated.rs "self.model.told(tree, &*self.law" "self.model.state(tree, &*self.law"
try FieldDsstPropagator src/propagation/field/dsst.rs "let xy = |v: Vector3| if for_rates {" "let xy = |v: Vector3| if !for_rates {"
try FieldDsstPropagator src/propagation/field/dsst.rs "let mean = mean.convert(orbit.variables)?;" ""
try FieldDsstPropagator src/propagation/field/numerical.rs "rates.filter(|_| self.averaging.is_none()).map_or(" "rates.map_or("
try FieldDsstPropagator src/propagation/field/ode.rs "let started = if begun { Ok(()) }" "if !begun { search.problem.stepped(&search.part)?; } let started = if begun { Ok(()) }"
try FieldDsstPropagator src/dsst.rs "/ (a2.square() * eta);" "/ (a2 * a2 * eta);"
CASES="20 seed=9"
try FieldDsstPropagator src/propagation/field/dsst.rs "orbit.get(Longitude(Anomaly::Eccentric))?;" ""
CASES="20 seed=7"
try FieldDsstPropagator src/propagation/field/numerical.rs "self.model.averaging.is_some() || self.model.forces" "self.model.forces"
CASES="20 seed=10"
try FieldDsstPropagator src/dsst/third_body.rs "let c2 = c.square();" "let c2 = c * c;"
try FieldDsstPropagator src/propagation/field/numerical.rs "let told = if last { steps.last(&leg)" "let told = if let Err(why) = leg.current() { Err(why) } else if last { steps.last(&leg)"
CASES="20 seed=7"
try FieldDsstPropagator src/propagation/field/numerical.rs "if !self.seen.is_empty() { self.here(at)?; }" ""
CASES=1 try FieldDsstPropagator src/propagation/field/dsst.rs "let count = slot.terms.first().ok_or_else(no_dates)?.len();
        let of" "let count = slot.terms.first().ok_or_else(no_terms)?.len();
        let of"
unset CASES
# one: the only case to run, of some thousand, and then what try gets
one() { checked=${checked// $2:$CASES / }; JAVA_OPTS="${JAVA_OPTS:--Xmx2g} -Dcase=$1" try "${@:2}"; }
# the last part says itself which kinds of propagators show an error
FORMULA="1200 0 KEPLER,BROUWER,ECKSTEIN,TLE,NAVIGATION,SBAS,GLONASS,INTELSAT" STORED="1200 0 STORED,ADAPTED" CASES=$FORMULA
m=src/propagator/common.rs
try Propagator $m "self.start = Some(state.date);" ""
try Propagator $m "self.complete(self.initial.clone().ok_or_else(|| self.no_start())?)" "self.initial.clone().ok_or_else(|| self.no_start())"
try Propagator $m "        *self.kept.get_mut() = kept;" "        self.kept.get_mut().extend::<Vec<_>>(kept);"
try Propagator $m "path: &there })?, Tree::GCRF, frame, now)" "path: &there })?, Tree::GCRF, Tree::GCRF, now)"
m=src/propagator/formula.rs
try Propagator $m "if EVER.contains(&start) { return Err(Orekit::CannotStartPropagationFromInfinity.into()); }" ""
try Propagator $m "        self.common.begin();" ""
try Propagator $m "self.last[0] = start;" "if self.last[0] == EVER[0] { self.last[0] = start; }"
CASES="300 1 STORED"
try Propagator $m "let first = usable(self.state(start).map_err" "let first = usable(self.state(target).map_err"
CASES="600 1 STORED"
try Propagator $m "let first = usable(self.state(start).map_err" "let first = Ok::<State, Error>(self.state(start).map_err"
CASES=$FORMULA
try Propagator $m "        self.last[1] = end.date;" ""
try Propagator $m "        self.common.start = Some(end.date);" ""
CASES="8000 1 STORED"
one 598 Propagator $m "        usable(end)" "        Ok(end)"
CASES=$FORMULA
try Propagator $m "own: self.common.anew(Some(usable(self.initial()?)?)), last: EVER" "own: self.common.clone(), last: EVER"
try Propagator $m "View { of: Self { followed: self.followed.clone(), ..self.clone() }, own: self.common.anew(Some(usable(self.initial()?)?)), last: EVER, span: if a <= b { [a, b] } else { [b, a] } }))" "View { of: Self { followed: self.followed.clone(), ..self.clone() }, own: self.common.anew(Some(usable(self.initial()?)?)), last: EVER, span: [a, b] }))"
try Propagator $m "        std::mem::swap(&mut self.of.last, &mut self.last);
        self.of.bare = true;" "        self.of.bare = true;"
try Propagator $m "        self.own.set(state.clone());" ""
try Propagator $m "        self.of.reset(state)" "        Ok(())"
try Propagator $m "Theory::BrouwerLyddane(..) | Theory::EcksteinHechler(_) | Theory::Tle(_), _) => Adopted::Given" "Theory::BrouwerLyddane(..) | Theory::EcksteinHechler(_), _) => Adopted::Given"
CASES="1100 1 NAVIGATION"
try Propagator $m "(_, Err(_)) => Adopted::Former," "(_, Err(_)) => Adopted::Given,"
CASES=$FORMULA
try Propagator $m "(Theory::Kepler(_), _) => Adopted::Fitted," "(Theory::Kepler(_), _) => Adopted::Given,"
try Propagator $m "            _ => Adopted::Own," "            _ => Adopted::Given,"
try Propagator $m "?.path, mass_rate: 0.0, ..given.clone() }" "?.path, ..given.clone() }"
try Propagator $m "ToInertial::Whole(&to_inertial)" "ToInertial::Moving(&|_| crate::frames::Transform::from(to_inertial()).spin)"
try Propagator $m "let [ax, ay, az] = message.state[2];" "let [ax, ay, az] = [0.0; 3];"
m=src/propagator/state.rs
try Propagator $m "Self::Orbit(o.shifted(0.0)?)" "Self::Orbit(*o)"
try Propagator $m "o.position_alone()" "o.position"
try Propagator $m "self.0.retain(|n| n.0 != name);" ""
try Propagator $m "tree.attitude(self.attitude, self.frame, frame, self.date)" "tree.attitude(self.attitude, frame, self.frame, self.date)"
try Propagator $m "= tree.state(self.frame, frame, self.date, [position" "= tree.state(self.frame, Tree::GCRF, self.date, [position"
try Propagator $m "attitude: self.attitude.shifted(dt), mass: self.mass + dt * self.mass_rate" "attitude: self.attitude, mass: self.mass + dt * self.mass_rate"
try Propagator $m "mass: self.mass + dt * self.mass_rate, data" "mass: self.mass, data"
try Propagator $m "x.len() >= rates.len()" "x.len() + 1000 >= rates.len()"
try Propagator $m "{ *x += dt * rate; }" "{ let _ = (x, rate); }"
try Propagator src/propagator.rs "self.run(start, target, along)" "self.run(self.initial().map_or(start, |s| s.date), target, along)"
m=src/attitude/law.rs
try Propagator $m "axes.rate = axes.rate + none;" ""
KEPT=$CASES CASES="333 2 ADAPTED"
CASES=$KEPT
try Propagator $m "if [s.position, s.velocity].iter().all(|v| [v.x, v.y, v.z].iter().all(|x| x.is_finite())) { return Err(no_axes()); }" ""
try Propagator src/analytical/brouwer_lyddane.rs "+ 2.0 * dt_m2.0[0]" "+ dt_m2.0[0]"
try Propagator src/analytical/brouwer_lyddane.rs "self.rates[2] * self.n0" "self.rates[1] * self.n0"
# satellites that stand still above the Earth, next to the longitude of 180 degrees
CASES="3000 0 SBAS,GLONASS,INTELSAT"
try Propagator src/ellipsoid.rs "if longitude < -3.0 { normalize_angle(longitude, 0.0) } else { longitude }" "longitude"
try Propagator src/geodetic.rs "Second { v: normalize_angle(longitude.v, 0.0), ..longitude }" "longitude"
try Propagator src/geodetic.rs "Second { v: again(longitude.v), ..longitude }" "longitude"
CASES=$STORED
m=src/propagator/kept.rs
CASES="4000 1 FREE"
one 27 Propagator $m "const BEYOND: f64 = 1.0;" "const BEYOND: f64 = 0.7;"
# a stored flight that ends with a step without length is rare
CASES="60000 12 STORED"
one 31582 Propagator $m "last || self.table.reaches(date) }" "last || true }"
CASES=$STORED
CASES="4000 22 NUMERICAL"
one 3070 PropagatorEvent $m "        recording.ready(span[0].since(start), t);" ""
CASES=$STORED
try Propagator $m "    type Memory = ();
    const ANEW: bool = true;" "    type Memory = ();"
try Propagator $m "Point { mass_rate: there.mass_rate," "Point { mass_rate: 0.0,"
try Propagator $m "attitude: self.turns.then_some(there.attitude)" "attitude: Some(there.attitude)"
try Propagator $m "fn turned(&mut self) { self.turns = false; }" ""
m=src/propagator/joined.rs
CASES="3000 0 STORED"
one 1342 Propagator $m "partition_point(|p| p.0 <= date)" "partition_point(|p| p.0 < date)"
CASES=$STORED
try Propagator $m "{ parts[i].1 = part; }" "{ }"
try Propagator $m "if self.turned { Point { attitude: None, mass_rate: 0.0, ..there } }" "if self.turned { Point { mass_rate: 0.0, ..there } }"
CASES="8000 1 STORED"
one 999 Propagator $m "if self.turned { Point { attitude: None, mass_rate: 0.0, ..there } }" "if self.turned { Point { attitude: None, ..there } }"
CASES=$STORED
try Propagator $m "    fn initial(&self) -> Option<Result<State, Error>> { Some(lock(&self.parts[0].1).initial()) }" ""
try Propagator $m "Some(if moving {" "Some(if false {"
try Propagator $m "self.date() && !self.before()" "self.date()"
try Propagator $m "for (name, values) in before.data.iter() { if after.data.get(name).is_none() { after.data.put(name.clone(), values); } }" ""
try Propagator $m "(Adopted::Former, lock(&self.reference).reset(state))" "(Adopted::Given, lock(&self.reference).reset(state))"
try Propagator $m "    fn initial(&self) -> Option<Result<State, Error>> { Some(lock(&self.reference).initial()) }" ""
CASES="2000 21 NUMERICAL"
one 731 PropagatorEvent src/propagation/ode.rs "find_from(near.unwrap_or(self.near), t)" "find_from(self.near, t)"
NUMERICAL="300 0 NUMERICAL" OTHERS="300 0 MEAN,FREE,INTEGRATED" CASES=$OTHERS
m=src/propagator/integrated.rs
try Propagator $m "        if from.date == target {" "        if false {"
try Propagator $m "{ self.common.attitude_alone(from.date, path)?; }" "{ }"
try Propagator $m "if ahead || !self.stays {" "if !self.stays {"
try Propagator $m "if ahead || !self.stays {" "if true {"
try Propagator $m "            self.dynamics.arrived();" ""
try Propagator $m "if first != start { self.leg(start, Along::default(), true)?; }" "if first != start { self.leg(start, Along::default(), false)?; }"
try Propagator $m "self.dynamics.told(self.common.world, end)" "Ok(end)"
try Propagator $m "if done.t == end { target } else { start.shifted(done.t) }" "start.shifted(done.t)"
CASES="4000 1 FREE"
one 375 Propagator $m "take_if(|_| leg.ahead)" "take_if(|_| false)"
one 375 Propagator $m "        self.free.stop = self.free.stop.or(stop);" "        let _ = stop;"
CASES="6000 5071 FREE"
one 175 PropagatorEquations $m "        self.kept = None;" ""
CASES=$NUMERICAL
try Propagator $m "slope.filter(|_| common.mass_rates).map_or(0.0, |s| s[6])" "0.0"
try Propagator $m "filter(|m| leg.ahead && !m.impulses.is_empty())" "filter(|_| false)"
try Propagator $m "forces.more.is_some_and(|m| m.oriented() || m.burns())" "forces.more.is_some_and(|m| m.burns())"
try Propagator $m "forces.maneuvers.is_some_and(|m| m.follow_the_satellite() || m.impulses.iter().any(|i| i.own))" "false"
m=src/propagator/kept.rs
try Propagator $m "if end.since(start) == t { end } else { start.shifted(t) }" "start.shifted(t)"
try Propagator $m "    const SEARCHES: bool = true;
    const ANEW: bool = true;" "    const SEARCHES: bool = true;"
CASES="300 0 MEAN"
try Propagator src/propagator/mean.rs "self.given = self.wanted;" ""
m=src/dsst/observed.rs
try Propagator $m "    if given {" "    if false {"
try Propagator $m "terms.all = all;" "let _ = all;"
try Propagator $m "if done.t == end { target } else { from.shifted(done.t) }" "from.shifted(done.t)"
m=src/dsst/osculating.rs
try Propagator $m "if self.forward { s.0 <= date } else { s.0 > date }" "s.0 <= date"
try Propagator $m "all.steps.push((from, terms.clone()));" ""
CASES="400 0 INTEGRATED"
m=src/propagation/ode.rs
try Propagator $m "if past(step.h) { step.h = end; }" ""
try Propagator $m "if past(step.t0 + step.h) { step.h = end - step.t0; }" ""
try Propagator $m "let (mut y, c) = if theta <= 0.5 {" "let (mut y, c) = if theta <= 0.4 {"
try Propagator $m "[rest * turned, theta * rest * 2.0, -theta * turned]" "[rest * turned, theta * rest * 2.0, theta * turned]"
try Propagator $m "step.k[..4].copy_from_slice(&four);" "step.k[..4].copy_from_slice(&[four[0], four[1], four[2], four[2]]);"
CASES=200
m=src/propagator/steps.rs
try StepHandler $m "        self.last = None;" ""
try StepHandler $m "while forward != (next > end)" "while forward != (next >= end)"
try StepHandler $m "if let Some(last) = &self.last { self.handler.step(last)?; }" ""
try StepHandler $m "*last = step.at(next)?;" "*last = step.current()?.clone();"
try StepHandler $m "handler.begin(last, *target)" "handler.begin(last, last.date)"
try StepHandler $m "if let Some((last, _)) = &self.now { self.all[i].1.finish(last)?; }" ""
try StepHandler $m "if let Some((last, _)) = &self.now { for (_, h) in &mut self.all { h.finish(last)?; } }" ""
try StepHandler $m "now.0 = step.current()?.clone();" "now.0 = step.previous()?.clone();"
try StepHandler $m "        self.now = None;" ""
try StepHandler $m "        self.all.remove(i);" ""
try StepHandler $m "if !self.goes_on { self.states.clear(); }" "self.states.clear();"
try StepHandler $m "self.states.push(step.current()?.clone());" "self.states.push(step.previous()?.clone());"
m=src/propagator/formula.rs
try StepHandler $m "                handler.begin(&first, target)?;" "                handler.begin(&first, start)?;"
try StepHandler $m "ends: [&first, &end]" "ends: [&end, &end]"
try StepHandler $m "forward: target >= start" "forward: target > start"
try StepHandler $m "                handler.finish(&end)?;" "                handler.finish(&first)?;"
try StepHandler $m "{ self.by.state(date) }" "{ self.by.state(date.shifted(1e-6)) }"
CASES="60 0 NUMERICAL,FREE,MEAN"
m=src/propagation/observed.rs
try StepHandler $m "std::mem::replace(&mut self.from, End { inside: true, ..to })" "std::mem::replace(&mut self.from, End { inside: false, ..to })"
try StepHandler $m "if self.cut { self.show(End { t: done.t, y: done.y, slope: done.slope, inside: self.within() }); }" ""
try StepHandler $m "self.cut = action == Action::Stop;" ""
try StepHandler $m "        self.cut = true;" ""
try StepHandler $m "if !self.cut { self.show(" "{ self.show("
try StepHandler $m "slope: step.slopes()[1], inside: false" "slope: step.slopes()[0], inside: false"
try StepHandler $m "forward: self.end > 0.0," "forward: true,"
unset CASES
# events on the way, by formula and by integration
WAY="200 0 KEPLER,ECKSTEIN_HECHLER,TLE,ADAPTED,NAVIGATION" STEP="300 0 NUMERICAL,FREE,MEAN,INTEGRATED"
CASES=$WAY
m=src/propagator/formula.rs
try PropagatorEvent $m "        watch.begin(&first, target)?;" "        watch.begin(&first, first.date)?;"
try PropagatorEvent $m "{ handler.begin(&first, target)?; }" "{ handler.begin(&first, first.date)?; }"
try PropagatorEvent $m "watch.look.events().map(|e| EventState::new(e, forward, first.date))" "watch.look.events().map(|e| EventState::new(e, true, first.date))"
# among more cases, one goes on for ever with this error before another shows other values
CASES="12 0 NAVIGATION"
try PropagatorEvent $m "let gone = if begun { Ok(()) } else {" "let gone = {"
CASES=$WAY
try PropagatorEvent $m "None => { show([&last, &to])?; (to, ends[1].1) }" "None => { show([&to, &to])?; (to, ends[1].1) }"
try PropagatorEvent $m "None => { show([&last, &to])?; (to, ends[1].1) }" "None => (to, ends[1].1),"
try PropagatorEvent $m "let (end, place) = (self.state(date)?, self.asked(date)); show([&last, &end])?; (end, place)" "(self.state(date)?, self.asked(date))"
try PropagatorEvent $m "let (end, place) = (self.state(date)?, self.asked(date)); show([&last, &end])?; (end, place)" "show([&last, &last])?; (to, ends[1].1)"
try PropagatorEvent $m "let new = new.unwrap_or(last);" "let new = last;"
try PropagatorEvent $m "self.reset_from(&new, forward)?;" "self.reset_from(&new, true)?;"
try PropagatorEvent $m "                    watch.look.restart(new.date);" ""
try PropagatorEvent $m "from = self.state(new.date)?;" "from = new;"
try PropagatorEvent $m "if let Some(handler) = steps { handler.finish(&end)?; }" ""
try PropagatorEvent $m "            watch.finish(&end)?;" ""
try PropagatorEvent $m "self.watch.look.interval(event) { return Some(constant); }" "self.watch.look.interval(event) { return Some(constant / 2.0); }"
try PropagatorEvent $m "ends: [&self.from, here]" "ends: [here, here]"
try PropagatorEvent $m "        self.from = here;" ""
try PropagatorEvent $m "{ After::Start } else { After::Numbers }" "{ After::Nothing } else { After::Numbers }"
m=src/propagator/joined.rs
try PropagatorEvent $m "lock(&self.reference).reset_from(state, forward).map(|()| After::Nothing)" "Ok(After::Nothing)"
m=src/propagator/events.rs
try PropagatorEvent $m "detector: k, state: &told," "detector: k, state,"
try PropagatorEvent $m "let (told, increasing) = self" "let (told, _) = self"
m=src/events/lookout.rs
try PropagatorEvent $m "whole: orbit.filter(|o| o.is_whole())," "whole: None,"
try PropagatorEvent $m "turned: Some(s.attitude.rotation)" "turned: None"
try PropagatorEvent $m "threshold: d.threshold, max_calls" "threshold: 2.0 * d.threshold, max_calls"
try PropagatorEvent $m "fn restart(&mut self, date: Epoch) { for l in &mut self.live { l.restart(self.target >= date); } }" "fn restart(&mut self, _: Epoch) { }"
CASES="4000 28 NUMERICAL"
one 2737 PropagatorEvent $m "l.restart(self.target >= date)" "l.restart(date == date && self.forward)"
CASES="4000 30 NUMERICAL"
one 1290 PropagatorEvent src/propagator/formula.rs "if end.date == target && self.formula.reaches(target)" "if self.formula.reaches(target)"
CASES="4000 32 NUMERICAL"
one 1515 PropagatorEvent src/propagator/integrated.rs "norm_sq() > FAR * FAR" "norm_sq() > f64::INFINITY"
CASES="6000 21 MEAN"
one 5327 PropagatorEvent src/propagator/integrated.rs "const TILTED: f64 = 1.0e6;" "const TILTED: f64 = f64::INFINITY;"
one 2496 PropagatorEvent src/dsst.rs "e2 >= 0.9 || e2.sqrt() + reach >= 1.0" "e2 >= 0.9"
CASES=$WAY
try PropagatorEvent $m "effect.applied(&flight::State { date: s.date, orbit: *orbit, mass: s.mass }, view, self.forward)" "effect.applied(&flight::State { date: s.date, orbit: *orbit, mass: s.mass }, view, true)"
try PropagatorEvent $m "self.detectors[k].interval.at(view, self.target >= s.date)" "self.detectors[k].interval.at(view, true)"
CASES=$STEP
try PropagatorEvent $m "effect.kick(view.turned_by(*attitude, || Ok(view.at))?, view, None, s.mass, self.forward)?" "effect.kick(view.turned_by(*attitude, || Ok(view.at))?, view, None, s.mass, true)?"
try PropagatorEvent $m "m.turns().then(|| !m.frozen())" "m.turns().then_some(true)"
try PropagatorEvent $m "m.turns().then(|| !m.frozen())" "None"
try PropagatorEvent src/propagator/events.rs "{ if let Some(changed) = self.changed { changed(new); } }" "{ let _ = new; }"
m=src/propagator/integrated.rs
try PropagatorEvent $m "if let Some(watch) = &mut watch { watch.finish(&from)?; }" ""
try PropagatorEvent $m "let heard = watch.map_or(Ok(()), |mut w| w.finish(&end));" "let heard: Result<(), Error> = Ok(());"
m=src/propagation/observed.rs
try PropagatorEvent $m "if let Some(watch) = &mut self.watch { watch.begin(&first, target)?; }
                self.handler.begin(&first, target)" "self.handler.begin(&first, target)?;
                if let Some(watch) = &mut self.watch { watch.begin(&first, target)?; }
                Ok(())"
try PropagatorEvent $m "(!slope[..P::CONTROLLED].iter().any(|x| x.is_nan()) || self.inner.goes_on())" "true"
try PropagatorEvent $m "        self.inner.noted(event.t);" ""
try PropagatorEvent $m "        self.new = new;" "        drop(new);"
try PropagatorEvent $m "        self.slope = slope();" "        self.slope = [0.0; N];"
try PropagatorEvent $m "if let Some(watch) = &mut self.watch { watch.look.restart(self.start.shifted(t)); }" "let _ = t;"
try PropagatorEvent $m "Some(new) => (new.date.since(self.start)," "Some(new) => (event.t,"
try PropagatorEvent $m "let action = match event.event.checked_sub(self.others()) {" "let action = match event.event.checked_sub(0) {"
try PropagatorEvent $m "Some(kind) => orbit.angle_alone(kind)?" "Some(_) => last"
CASES="300 0 NUMERICAL,FREE,MEAN,INTEGRATED"
try PropagatorEvent src/propagation/observed.rs "        self.inner.resumed(t, &y);" ""
m=src/propagation/mod.rs
try PropagatorEvent $m "fn noted(&mut self, t: f64) { if let Some(r) = &mut self.recording { r.event(t); } }" "fn noted(&mut self, _: f64) { }"
try PropagatorEvent $m "        if let Some(r) = &mut self.recording { r.cut(); }" ""
m=src/dsst/course.rs
try PropagatorEvent $m "fn noted(&mut self, t: f64) { if let Some(r) = &mut self.recording { r.event(t); } }" "fn noted(&mut self, _: f64) { }"
try PropagatorEvent $m "{ r.cut(); }
        self.latest = None;
        self." "{ }
        self.latest = None;
        self."
m=src/propagation/ode.rs
try PropagatorEvent $m "if stop || !restarted && (t - end).abs() < ulp {" "if stop || (t - end).abs() < ulp {"
unset CASES
# what a copy keeps after an event, and numbers that change there
m=src/propagator/formula.rs
CASES="12 3 NAVIGATION"
try PropagatorEvent src/events/flying.rs "o.acceleration()?; Ok(Place::from(&o))" "Ok(Place::from(&o))"
CASES="92 20 KEPLER"
try PropagatorEvent $m "            self.changed.push((after, state.clone(), before));" ""
try PropagatorEvent $m "{ _ = self.of.follow(after, &state, before); }" "{ _ = (after, state, before); }"
CASES="400 0 KEPLER,TLE"
try PropagatorData $m "            self.changed.push((after, state.clone(), before));" ""
CASES="8 1 BROUWER_LYDDANE"
try PropagatorData $m "            self.changed.push((after, state.clone(), before));
            return Ok(());" "            self.changed.push((after, state.clone(), before));"
CASES="420 3 BROUWER_LYDDANE"
try PropagatorEvent $m "{ After::Start } else { After::Numbers }" "{ After::Start } else { After::Nothing }"
# rare starts and searches
CASES="150 1 STORED"
try PropagatorEvent src/propagator/events.rs "self.look.why().map_or(Ok(()), Err)" "Ok(())"
try PropagatorEvent src/events/scene.rs "(_, None) if is_fall(p, v) && (angle == Angle::Anomaly || self.a() > 0.0) => Err(Hipparchus::ZeroNorm.into())," ""
CASES="1500 5071 NAVIGATION"
one 1218 PropagatorEvent src/propagator/formula.rs "failed.or_else(|| watch.look.why())" "failed"
CASES="417 0 KEPLER"
try PropagatorEvent src/propagator/events.rs "if let Effect::Add { .. } = effect { &told } else { state }" "state"
CASES="257 3 NUMERICAL"
try PropagatorEvent src/propagator/events.rs "if let Effect::Add { .. } = effect { &told } else { state }" "&told"
CASES="291 0 NAVIGATION"
try PropagatorEvent src/events/live.rs "let moved = orbit.later(dt).map_err(|why| self.fails(why)).ok();" "let moved = orbit.shifted(dt).map_err(|why| self.fails(why)).ok();"
CASES="60 0 MEAN"
try PropagatorEvent src/propagator/events.rs "Answer::Change(Effect::Restart) => None," "Answer::Change(Effect::Restart) => Some(told.clone()),"
CASES="934 0 NUMERICAL"
try PropagatorData src/propagation/observed.rs "End { inside: true, ..to }" "to"
CASES="2050 0 MEAN"
try PropagatorData src/dsst/osculating.rs "        if self.turned {" "        if false {"
CASES="3914 11 MEAN"
try Propagator src/propagator/integrated.rs "        self.dynamics.begins(&from, numbers.is_ok());" ""
CASES="64 22 MEAN"
try Propagator src/dsst/osculating.rs "            if let Some(all) = &mut self.all {
                let last" "            if let Some(all) = self.all.as_mut().filter(|_| false) {
                let last"
CASES="34 20 FREE"
try Propagator src/propagation/mod.rs "for v in &mut slope[..3] { *v += 0.0; }" ""
CASES="96 20 FREE"
try PropagatorEvent src/propagator/formula.rs "let own = self.formula.dated(date, &memory);" "let own = date;"
CASES="256 22 NUMERICAL"
try PropagatorEvent src/propagation/observed.rs "self.inner.is_over() || self.failed.is_some()" "self.failed.is_some()"
CASES="1040 24 NUMERICAL"
try PropagatorEvent src/propagation/observed.rs "if self.inner.is_over() || self.watch" "if self.watch"
# (that handlers hear no step whose last slope fails is also seen by a test in src/propagation/observed.rs)
CASES="1199 24 FREE"
try PropagatorEvent src/propagator/formula.rs "let end = self.again(end, place)?;" ""
CASES="300 30 NUMERICAL,FREE,MEAN"
try PropagatorEvent src/propagator/formula.rs "                self.again(end, place)?
" "                { _ = place; end }
"
CASES="784 24 INTEGRATED"
try PropagatorEvent src/propagator/formula.rs "if to.date == target && !self.formula.reaches(target)" "if !self.formula.reaches(target)"
# (that a propagation past such an end is refused, where Orekit never returns, is seen by a test in src/propagator/tests.rs)
CASES="54 23 NUMERICAL"
try PropagatorEvent src/propagation/events.rs "if !at.0.serves(pending.t) { track.give_up(&at); return Err(Lost::internal(at.0)); }" ""
CASES="51 24 NUMERICAL"
try PropagatorEvent src/events/measures.rs "if b.x.is_nan() { b.x } else { s.known((s.here() - o).angle(b - o) - angle) }" "s.known((s.here() - o).angle(b - o) - angle)"
CASES="419 25 NUMERICAL"
try PropagatorEvent src/propagation/observed.rs "(self.inner.gives_state(own) ||" "(false ||"
CASES="1977 0 FREE"
try PropagatorEvent src/propagation/events.rs "        if self.pending.is_some_and(|p| self.before(p.t, at.0)) { return Err(Lost::internal(at.0)); }" ""
CASES="446 0 NAVIGATION"
try PropagatorData src/propagator/formula.rs "return done;" "return Ok(());"
CASES="354 5 NAVIGATION"
try PropagatorData src/propagator/formula.rs "if let Some(original) = self.of.original.take() { self.of.common = *original; }" "self.of.original = None;"
CASES="645 9 MEAN"
try PropagatorEvent src/dsst/osculating.rs "        self.some.take().map(|s| s.0).or(all)" "        all"
CASES="262 9 MEAN"
try PropagatorEvent src/propagation/observed.rs "if s.velocity().x.is_nan() { Err(nowhere(s.date)) } else { Ok(s) }" "Ok(s)"
CASES="497 9 GLONASS"
try PropagatorEvent src/orbits/orbit.rs "if p == Vector3::ZERO && matches!(variables, Variables::Cartesian | Variables::Keplerian(_)) && !(a.scale(p.norm_sq()).norm() < mu * 1e-9) { return Err(Hipparchus::CannotNormalizeAZeroNormVector.into()); }" ""
CASES="306 8 MEAN"
try PropagatorEvent src/propagation/ode.rs "if let Some(last) = self.pieces.last_mut() { last.1 = end; }" ""
CASES="558 2 FREE"
try PropagatorEvent src/propagation/observed.rs "is_none_or(|step| !step.is_point())" "is_none_or(|_| true)"
CASES="503 2 NUMERICAL"
try PropagatorEvent src/propagator/kept.rs "fn asked(&self, date: Epoch, near: &mut Option<usize>) -> Option<usize> { self.recording.asked(date.since(self.start), near) }" ""
CASES="997 6 NUMERICAL"
try PropagatorEvent src/propagation/mod.rs "            self.left_range = true;
            if self.reason" "            if self.reason"
CASES="570 7 MEAN"
try PropagatorEvent src/dsst/observed.rs "averaged.short_periods_of(&[(from, mean, mass)], |_| x);" "averaged.short_periods(&[(from, mean, mass)]);"
CASES="460 7 NAVIGATION"
try PropagatorEvent src/propagator/formula.rs "        if self.is_lost() { return Action::Stop; }" ""
CASES="64 3 MEAN"
try PropagatorEvent src/dsst/osculating.rs "if from != self.from { (self.from, self.before)" "{ (self.from, self.before)"
CASES="40 1 MEAN"
try PropagatorEvent src/dsst/observed.rs "(short && y[1] * y[1] + y[2] * y[2] >= 1.0, y)" "(short && y[1] * y[1] + y[2] * y[2] >= 0.25, y)"
unset CASES
# an impulse of the forces at the date where another event has changed a number, going backward: two cases
CASES="1500 7 NUMERICAL"
try PropagatorEvent src/propagation/observed.rs "self.inner.gives_state(own)" "false"
# an engine that starts by an eclipse, on an orbit into the Earth: one case
# a step that ends on no ellipse, and would be rejected: one case
CASES="1500 7 MEAN"
try PropagatorData src/dsst.rs "e2 >= 0.9 || e2.sqrt() + reach >= 1.0" "false"
unset CASES
CASES="100 0 NAVIGATION,SBAS,STORED"
try Propagator src/propagator/common.rs "filter(|(of, _)| *of == key)" "filter(|(of, _)| of.0 == key.0)"
CASES="300 0 STORED"
try Propagator src/propagator/common.rs "latest(&kept.spin, (frame, self.date), ||" "latest(&kept.spin, (frame, Epoch::J2000), ||"
unset CASES
# numbers that are computed for each state
CASES="200 0 KEPLER,TLE,ADAPTED,NUMERICAL,FREE,INTEGRATED"
m=src/propagator/provided.rs
try PropagatorData $m "if p.waits(&state) => waiting.push(*one)," "if p.waits(&state) => (),"
try PropagatorData $m "if p.waits(&state) =>" "if false && p.waits(&state) =>"
try PropagatorData $m "if waiting.len() == left.len() { break; }" "if waiting.len() == left.len() { return Err(Error::NoState); }"
try PropagatorData $m "        left = waiting;" "        break;"
try PropagatorData $m "state = change(state)?," "_ = change(state.clone())?,"
try PropagatorData $m "Self::Change(_) => \"\"" "Self::Change(_) => \"change\""
try PropagatorData src/propagator/common.rs "data.iter().filter(|(name, _)| !self.manages(name))" "data.iter().filter(|(name, _)| name.len() < 1000)"
m=src/propagator/common.rs
try PropagatorData $m "if self.manages(name) { Err(Error::new(Orekit::AdditionalStateNameAlreadyInUse, [name.into()])) } else { Ok(()) }" "{ let _ = name; Ok(()) }"
try PropagatorData $m "Provided::Numbers(p) => p.begin(first, target)," "Provided::Numbers(p) => p.begin(first, first.date),"
try PropagatorData $m "provided: self.provided.clone(), mass_rates" "mass_rates"
try PropagatorData $m "        fill(&self.provided, state)" "        if self.provided.len() > 1 { state = fill(&self.provided[1..], state)?; } fill(&self.provided, state)"
try PropagatorData $m "self.others(&state.data)).map(" "state.data.iter()).map("
m=src/propagator/formula.rs
try PropagatorData $m "        self.common.announce(target)?;" ""
CASES="3000 0 NUMERICAL"
one 443 PropagatorData src/propagator/kept.rs "for (name, values) in common.others(data) {" "for (name, values) in data.iter() {"
CASES="200 0 KEPLER,TLE,ADAPTED,NUMERICAL,FREE,INTEGRATED"
try PropagatorData $m "&self.common.provided }" "&[] }"
try PropagatorData $m "{ self.common.provided.retain(|p| p.name() != name); }" "{ _ = name; }"
try PropagatorData $m "{ self.own.provided.retain(|p| p.name() != name); }" "{ _ = name; }"
try PropagatorData $m "{ self.own.provide(new) }" "{ self.own.provide(new.clone())?; self.of.provide(new) }"
m=src/propagator/integrated.rs
try PropagatorData $m "        self.common.announce(target)?;" ""
try PropagatorData $m "if turned == Turned::Whole { common.whole(state, beside) } else { Ok(state) }" "{ let _ = beside; Ok(state) }"
try PropagatorData src/propagator/kept.rs "Self::with(common.anew(None), kept, &data)" "Self::with_numbers(common.world, common.frame, kept, common.law.clone(), &data)"
# what a former or a first initial state has to do with it
m=src/propagator/formula.rs
CASES="200 0 KEPLER"
try PropagatorData $m "matches!(self.theory(), Theory::Kepler(_))" "false"
CASES="150 0 NAVIGATION"
try PropagatorData $m "matches!(self.theory(), Theory::Navigation(..))" "false"
try PropagatorData $m "let done = self.follow(after, state, before);" "let done = Ok(());"
CASES="100 0 STORED"
try PropagatorData $m "else if self.formula.starts_plain()" "else if false"
try PropagatorData src/stored.rs "fn starts_plain(&self) -> bool { false }" "fn starts_plain(&self) -> bool { true }"
CASES="300 0 STORED"
try PropagatorData $m "_ if own != date || !self.formula.reaches(date) => return Err(never_there(date))," ""
# what a handler beside an integration passes on of the problem, which matters low in the atmosphere; `whole` does not matter yet, since nobody can give equations beside mean elements
CASES="3000 31 NUMERICAL"
m=src/propagation/observed.rs
try StepHandler $m "{ self.inner.doubts(y) }" "{ let _ = y; false }"
try StepHandler $m "{ self.inner.may_refuse() }" "{ false }"
# an engine that starts by an eclipse, on an orbit into the Earth: one case
CASES="3000 32 NUMERICAL"
try StepHandler $m "if self.inner.is_over() || self.watch" "if self.watch"
CASES="3000 31 NUMERICAL"
try Propagator src/propagation/mod.rs "lowest < LOW * LOW" "false"
unset CASES
# weather and delays with derivatives, for all types of numbers
CASES=600
m=src/troposphere/weather.rs
try FieldWeather $m "Self::NbsNrc => {
                let t = t.at_least(STEAM_START);" "Self::NbsNrc => {
                let t = if t.value() < STEAM_START { STEAM_START.into() } else { t };"
try FieldWeather $m 'if t.value() > STEAM_END { return Err(Error::unchecked("a temperature above those of the steam table")); }' ""
try FieldWeather $m "((T::from(-0.000256908) * t + 0.213166) * t" "(t * -0.000256908 * t + t * 0.213166"
try FieldWeather $m "((T::from(d) * dt + c) * dt + b) * dt + a" "((dt * d + c) * dt + b) * dt + a"
try FieldWeather $m "rh * cipm_enhancement(p, t) * saturated
            }
            Self::Wang1988 => rh * ((T" "saturated * cipm_enhancement(p, t) * rh
            }
            Self::Wang1988 => rh * ((T"
try FieldWeather $m "altitude: h, pressure: p, temperature: t, vapor: humidity.field_vapor(p, t, rh * (" "altitude: self.altitude, pressure: p, temperature: t, vapor: humidity.field_vapor(p, t, rh * ("
try FieldWeather $m "vapor: humidity.field_vapor(p, t, rh" "vapor: humidity.field_vapor(self.pressure, t, rh"
try FieldWeather $m "let t = self.temperature - dh * 6.5e-3;
        let p = self.pressure * (" "let t = self.temperature - dh * 6.5e-3;
        let p = T::from(self.pressure.value()) * ("
try FieldWeather $m "p / 100.0 * 3.14e-6 + c * c * 5.6e-7 + 1.00062" "p / 100.0 * 3.14e-6 + (c * c * 5.6e-7 + 1.00062)"
m=src/troposphere/gpt.rs
try FieldWeather $m "q * pressure / (q * 0.378 + 0.622)" "q * (pressure / (q * 0.378 + 0.622))"
try FieldWeather $m "/ T::from((x1 - x0) * (y1 - y0))" "/ ((x1 - x0) * (y1 - y0))"
try FieldWeather $m "(dy0 * z11 - dy1 * z10) * dx0" "(dy0 * z11 * dx0 - dy1 * z10 * dx0)"
try FieldWeather $m "[angle, angle * 2.0].map(|a| a.sin_cos())" "[angle, T::from(angle.value()) * 2.0].map(|a| a.sin_cos())"
try FieldWeather $m "(date.shift + self.since_start" "(date.shift * 0.999 + self.since_start"
try FieldWeather $m "let height = altitude - ground;" "let height = T::from(altitude.value()) - ground;"
try FieldWeather $m "(self.factor * (decrease + 1.0)).exp()" "(self.factor * decrease + self.factor).exp()"
try FieldWeather $m "l.factor.exp() * l.pressure" "l.factor.exp() * l.pressure.value()"
try FieldWeather $m "altitude: self.point.altitude, pressure: pressure * 100.0" "altitude: T::from(self.point.altitude.value()), pressure: pressure * 100.0"
try FieldWeather $m "self.value(GRADIENTS + i).map(|g| g * 0.00001)" "self.value(GRADIENTS + i).map(|g| g / 100000.0)"
try FieldWeather $m "[AH, AW].map(|k|" "[AH, AH].map(|k|"
try FieldWeather $m "point: FieldGeodetic { longitude, ..*point }" "point: *point"
m=src/troposphere/itu.rs
try FieldWeather $m "(self.south * (self.west * ne + east * nw)" "(self.south * self.west * ne + self.south * (east * nw)"
try FieldWeather $m "number(3 * k) - number(3 * k + 1) * Scalar::cos(" "number(3 * k) - Scalar::cos("
try FieldWeather $m "((second - node[3 * k + 2]) * OMEGA)" "(second * OMEGA - node[3 * k + 2] * OMEGA)"
try FieldWeather $m "let temperature = tm / -(alpha / ratio - 1.0);" "let temperature = tm * (-(alpha / ratio - 1.0)).inverse();"
try FieldWeather $m "(-(alpha * height / temperature - 1.0))" "(-(alpha * (height / temperature) - 1.0))"
try FieldWeather $m ".power(surface / (alpha * DRY));" ".power(surface / alpha / DRY);"
try FieldWeather $m "at(|c| c.pressure / c.gravity) * g" "at(|c| c.pressure * c.gravity.inverse()) * g"
try FieldWeather $m "(c.gravity * (c.decrease + 1.0) * c.mean_temperature)" "(c.gravity * ((c.decrease + 1.0) * c.mean_temperature))"
try FieldWeather $m "mean_temperature: tm - lapse * height, decrease," "mean_temperature: tm - lapse * height.value(), decrease,"
try FieldWeather $m "date.day_of_year(Scale::Utc(utc)) * JULIAN_DAY" "date.day_of_year(Scale::Tai) * JULIAN_DAY"
m=src/troposphere/weather.rs
try FieldWeather $m "steam(t) * rh" "steam(t) * rh.value()"
unset CASES
CASES=3000
m=src/troposphere/itu.rs
try FieldTroposphere $m "[(((c + 1.0).inverse() * BH + 1.0).inverse() * ah + 1.0)" "[(ah / ((c + 1.0).inverse() * BH + 1.0) + 1.0)"
m=src/troposphere/mapping.rs
try FieldTroposphere $m "(a / (b / (c + 1.0) + 1.0) + 1.0)" "(a / (b / (c + T::ONE) + 1.0) + T::ONE)"
try FieldTroposphere $m "if point.altitude.value() < 0.0 { T::ZERO } else { point.altitude }" "point.altitude.at_least(0.0)"
try FieldTroposphere $m "let [mean, amplitude, w] = niell(latitude.value());" "let [mean, amplitude, w] = niell(latitude.value() * 0.999);"
try FieldTroposphere $m "number(2.0 * PI) * ((day - first_day(latitude.value())) / 365.25)" "number(2.0 * PI) * (day - first_day(latitude.value())) / 365.25"
try FieldTroposphere $m "-(season * amplitude[i]) + mean[i]" "-(season * amplitude[i]) + number(mean[i])"
try FieldTroposphere $m "mean[i] + amplitude[i] * Scalar::cos(season - phase)" "mean[i] + amplitude[i] * Scalar::cos(season)"
try FieldTroposphere $m "(day - first_day(latitude.value())) / 365.0" "(day - first_day(latitude.value())) / 365.25"
try FieldTroposphere $m "number(2.0 * PI) * (day / 365.25)" "number(2.0 * PI) * day / 365.25"
try FieldTroposphere $m "field_vienna_three(latitude, point.longitude).map(|f| f[0] + f[1] * c1 + f[2] * s1 + f[3] * c2" "field_vienna_three(latitude, point.longitude).map(|f| f[0] + (f[1] * c1 + f[2] * s1) + f[3] * c2"
try FieldTroposphere $m "(sine.inverse() - field_fraction(HEIGHT.map(U::from), sine)) * lift(altitude)" "sine.inverse() * lift(altitude) - field_fraction(HEIGHT.map(U::from), sine) * lift(altitude)"
try FieldTroposphere $m "[h, WET_CHAO].map" "[h, CHAO].map"
try FieldTroposphere $m "let south = sin(latitude.value()) <= 0.0;" "let south = latitude.value() < 0.0;"
try FieldTroposphere $m "(T::from(c11 / 2.0) * (Scalar::cos(angle) + 1.0) + T::from(c10))" "(T::from(c11 / 2.0) * Scalar::cos(angle) + c11 / 2.0 + T::from(c10))"
try FieldTroposphere $m "(p * row[2 * i] * c + p * row[2 * i + 1] * s) * 1.0e-5" "(p * c * row[2 * i] + p * s * row[2 * i + 1]) * 1.0e-5"
try FieldTroposphere $m "let mut turns = [T::ZERO.sin_cos(); 13];" "let mut turns = [(T::ZERO, T::ZERO); 13];"
try FieldTroposphere $m "(T::combine([s1, c1], [c, s]), T::combine([c1, -s1], [c, s]))" "(s1 * c + c1 * s, T::combine([c1, -s1], [c, s]))"
try FieldTroposphere $m "*f = *f + (c * *a + s * *b);" "*f = *f + c * *a + s * *b;"
m=src/troposphere/tabulated.rs
try FieldTroposphere $m "a.total_cmp(&b).is_lt()" "a < b"
try FieldTroposphere $m "x[1..4].iter().filter(|&&k| !before(v, k)).count()" "x[1..4].iter().filter(|&&k| k <= v).count()"
try FieldTroposphere $m "|sum, &k| sum * t + k)" "|sum, &k| sum * t.value() + k)"
try FieldTroposphere $m "let used = piece.iter().rposition(|k| !k.is_zero()).unwrap_or(0);" "let used = 3;"
try FieldTroposphere $m "let used = piece.iter().rposition(|&k| k != 0.0).unwrap_or(0);" "let used = 3;"
try FieldTroposphere $m "a * number(t) * 2.0 + b" "a * number(t) * 2.0 - b"
try FieldTroposphere $m "- a * number(t1) * number(t1)) / number(t1)" "- a * number(t1 * t1)) / number(t1)"
try FieldTroposphere $m "(above * slope[1] + below * slope[2]) / (above + below) };
    let parabola = |at: usize, k: usize| {
        let (t, t1, t2) = (x[at] - x[k], x[k + 1] - x[k], x[k + 2] - x[k]);
        let a = (y[k + 2] - y[k] - number" "(above * slope[2] + below * slope[1]) / (above + below) };
    let parabola = |at: usize, k: usize| {
        let (t, t1, t2) = (x[at] - x[k], x[k + 1] - x[k], x[k + 2] - x[k]);
        let a = (y[k + 2] - y[k] - number"
try FieldTroposphere $m "elevation.at_most(PI) }" "at_most(elevation, PI) }"
try FieldTroposphere $m "at_most(if altitude.value() < 0.0 { T::ZERO } else { altitude }, 5000.0)" "altitude.at_least(0.0).at_most(5000.0)"
m=src/troposphere/mod.rs
try FieldTroposphere $m "if x.value() >= c { c.into() }" "if x.value() > c { c.into() }"
try FieldTroposphere $m "T::from((y[i + 1] - y[i]) / (x[i + 1] - x[i])) * (v - x[i]) + y[i]
" "T::from(y[i + 1] - y[i]) * (v - x[i]) / (x[i + 1] - x[i]) + y[i]
"
try FieldTroposphere $m "((dy0 * z11 - dy1 * z10) * dx0 - (dy0 * z01 - dy1 * z00) * dx1) / ((x1 - x0) * (y1 - y0))" "((dy0 * z11 - dy1 * z10) * dx0 - (dy0 * z01 - dy1 * z00) * dx1) / T::from((x1 - x0) * (y1 - y0))"
m=src/troposphere/delays.rs
try FieldTroposphere $m "if *self == Self::ModifiedSaastamoinen { w.field_at_altitude(" "if false { w.field_at_altitude("
try FieldTroposphere $m "w.field_at_altitude(held(point.altitude, 5000.0), Humidity::Wang1988)" "w.field_at_altitude(point.altitude, Humidity::Wang1988)"
try FieldTroposphere $m "T::from(PI * 0.5) - elevation.at_least(LOW_ELEVATION)" "T::from(PI * 0.5) - if elevation.value() < LOW_ELEVATION { T::from(LOW_ELEVATION) } else { elevation }"
try FieldTroposphere $m "(w.temperature.inverse() * 1255.0 + 0.05) * w.vapor * l0" "w.temperature.inverse() * 1255.0 * w.vapor * l0 + w.vapor * 0.05 * l0"
try FieldTroposphere $m "[hydrostatic * inv_cos, (wet - b" "[hydrostatic * inv_cos.value(), (wet - b"
try FieldTroposphere $m "let z = at_most(z, 0.5 * PI);" ""
try FieldTroposphere $m "k * (t * p * 1.084e-10)" "k * t * p * 1.084e-10"
try FieldTroposphere $m "k * 2.0 * (p * p / t * 4.734e-12)" "k * 2.0 * (p * (p / t) * 4.734e-12)"
try FieldTroposphere $m "+ 1.0) / factor).inverse(), b, hydrostatic" "+ 1.0).inverse() * factor), b, hydrostatic"
try FieldTroposphere $m "lift(self.scale * a) / (sine" "lift(T::from(a.value()) * self.scale) / (sine"
try FieldTroposphere $m "a2 * 6.0 + b * 4.0, a * 4.0 * (a2 + b * 3.0), a2 * a2 + a2 * 12.0 * b + b2 * 6.0,
        a * 4.0 * b * (a2 + b * 3.0), b2 * (a2 * 6.0 + b * 4.0)" "a2 * 6.0 + b * 4.0, a * 4.0 * (a2 + b * 3.0), a2 * a2 + b * a2 * 12.0 + b2 * 6.0,
        a * 4.0 * b * (a2 + b * 3.0), b2 * (a2 * 6.0 + b * 4.0)"
try FieldTroposphere $m "n * (r * inner)" "n * r * inner"
try FieldTroposphere $m "[w.pressure * 0.00002416579 * self.hydrostatic / site, w.vapor / site" "[w.pressure * (0.00002416579 * self.hydrostatic) / site, w.vapor / site"
try FieldTroposphere $m "point.altitude * k[3] + c * k[2] + (t * k[1] + k[0])" "point.altitude * k[3] + c * k[2] + t * k[1] + k[0]"
try FieldTroposphere $m "map(|delay| lift(delay) * f)" "map(|delay| lift(T::from(delay.value())) * f)"
m=src/troposphere/source.rs
try FieldTroposphere $m "slant: [h * zh, w * zw] })," "slant: [h * zh, w * zh] }),"
try FieldTroposphere $m "slant: [zh * h, zw * w] })," "slant: [zh * h, zw * h] }),"
try FieldTroposphere $m "Gradients::Zero => [T::ZERO; 2]," "Gradients::Zero => return Some(Delay { zenith: [zh, zw], slant: [zh * h, zw * w] }),"
try FieldTroposphere $m "Ok(Delay { zenith: [zh, zw], slant: [zh * h + dry, zw * w + wet] })" "Ok(Delay { zenith: [zh, zw], slant: [zh * h + dry, zw * w + dry] })"
try FieldTroposphere $m "air.field_at(a)?.temperature)),
            Self::One" "air.field_at(a)?.map(|x| T::from(x.value())).temperature)),
            Self::One"
try FieldTroposphere $m "slant: [table.field_slant(a.point.altitude, elevation, same)?, T::ZERO]" "slant: [table.field_slant(a.point.altitude, elevation, same).unwrap_or(T::ZERO), T::ZERO]"
try FieldTroposphere $m "let [dry, _] = self.hydrostatic.field_at(a)?;
        let wet = self.delay - dry;" "let [dry, _] = self.hydrostatic.field_at(a)?;
        let wet = -dry + self.delay.value();"
try FieldTroposphere $m "slant: [h * dry, w * wet] })" "slant: [h * dry, h * wet] })"
m=src/troposphere/itu.rs
try FieldTroposphere $m "field_gravity(p.altitude, latitude));
        [w.pressure * HYDROSTATIC / (g * DRY_MASS)" "field_gravity(p.altitude, latitude));
        [w.pressure / (g * DRY_MASS) * HYDROSTATIC"
try FieldTroposphere $m "((season + 1.0) * (c2 * 0.5) + c1) * -(" "((season * c2 + c2) * 0.5 + c1) * -("
try FieldTroposphere $m "(aw / (1.0 + BW / (1.0 + CW)) + 1.0)" "(aw * (1.0 / (1.0 + BW / (1.0 + CW))) + 1.0)"
try FieldTroposphere $m "(T::combine([s, k], [k, s]), T::combine([k, -s], [k, s]))" "(s * k * 2.0, T::combine([k, -s], [k, s]))"
m=src/measurements/correction/atmosphere.rs
try FieldTroposphere $m "spans.iter().rfind(|s| s.since <= date)" "spans.iter().rfind(|s| s.since < date)"
unset CASES
unset CASES
# delays in the ionosphere with derivatives, for all types of numbers
CASES="2000 Klobuchar"
m=src/ionosphere/klobuchar.rs
try FieldIonosphere $m "let turns = elevation / pi;" "let turns = elevation / PI;"
try FieldIonosphere $m "point.latitude * pi.inverse() + psi * c" "point.latitude / pi + psi * c"
try FieldIonosphere $m "point.latitude * pi.inverse() + psi * c)" "point.latitude * pi.inverse() + psi * c.value())"
try FieldIonosphere $m "+ psi * s / Scalar::cos(latitude * pi);" "+ psi * (s / Scalar::cos(latitude * pi));"
try FieldIonosphere $m "at_most((point" "T::at_most((point"
try FieldIonosphere $m "latitude + Scalar::cos((longitude - 1.617) * pi) * 0.064" "latitude + Scalar::cos(longitude * pi - 1.617 * PI) * 0.064"
try FieldIonosphere $m "magnetic * (magnetic * (magnetic * k[3] + k[2]) + k[1]) + k[0]" "magnetic * magnetic * (magnetic * k[3] + k[2]) + magnetic * k[1] + k[0]"
try FieldIonosphere $m "+ in_week(date.date);" "+ date.shift + in_week(date.date);"
try FieldIonosphere $m "let slant = (-turns + 0.53).powi(3) * 16.0" "let slant = (-turns + 0.53).powi(2) * (-turns + 0.53) * 16.0"
try FieldIonosphere $m "(local - 50400.0) * (pi * 2.0) /" "(local * (pi * 2.0) - 50400.0 * TWO_PI) /"
try FieldIonosphere $m "/ larger(72000.0, polynomial(&self.beta))" "/ polynomial(&self.beta).at_least(-1e9)"
try FieldIonosphere $m "slant * (larger(0.0, polynomial(&self.alpha)) *" "slant * (polynomial(&self.alpha) *"
try FieldIonosphere $m "x.powi(2) * 0.5 + x.powi(4) / 24.0" "x.powi(2) / 2.0 + x.powi(4) * (1.0 / 24.0)"
try FieldIonosphere $m "if x.value().abs() < 1.570 {" "if x.value().abs() < 1.5707 {"
CASES="2000 quick"
m=src/ionosphere/partials.rs
try FieldIonosphere $m "Real::abs(T::from(PI) * 0.5 - elevation)" "Real::abs(T::from(PI) * 0.5 - elevation * (1.0 + 3e-16))"
try FieldIonosphere $m "(-(k * k) + 1.0).sqrt().inverse()" "((-k + 1.0) * (k + 1.0)).sqrt().inverse()"
try FieldIonosphere $m "if a.value() < 0.0 { a + TWO_PI }" "if a.value() < 0.0 { a }"
try FieldIonosphere $m "content * field_slant(elevation, LAYER, height) *" "content * field_slant(T::from(elevation.value()), LAYER, height) *"
try FieldIonosphere $m "let base = earth.lowest_between(moving.plain(), fixed)?;
        let back" "let base = earth.lowest_between(fixed, moving.plain())?;
        let back"
try FieldIonosphere $m "[back.position(moving), back.position_fixed(fixed)]" "[back.position(Triple::fixed(moving.plain())), back.position_fixed(fixed)]"
try FieldIonosphere $m "if !passes[i] { return Ok(T::ZERO); }" ""
try FieldIonosphere $m "Ok(delay(0)? + delay(1)?)" "delay(0)"
try FieldIonosphere $m "content * 40.3e16 / (frequency * frequency)" "content * (40.3e16 / (frequency * frequency))"
try FieldIonosphere $m "if self.degree.max(self.order) >= SIZE { return T::from(f64::NAN); }" "if self.degree.max(self.order) >= SIZE - 1 { return T::from(f64::NAN); }"
try FieldIonosphere $m "(point.altitude + RADIUS) / (RADIUS + self.height)" "(point.altitude + RADIUS) / T::from(RADIUS + self.height)"
try FieldIonosphere $m "pi * 0.5 - elevation - Real::asin(ratio * Scalar::cos(elevation))" "pi * 0.5 - (elevation + Real::asin(ratio * Scalar::cos(elevation)))"
try FieldIonosphere $m "Real::asin(ratio * Scalar::cos(elevation))" "Real::asin(ratio * Scalar::cos(elevation).value())"
try FieldIonosphere $m "sl * cp + cl * sp * ca" "sl * cp + cl * (sp * ca)"
try FieldIonosphere $m "point.longitude + pi - east" "point.longitude - east"
try FieldIonosphere $m "longitude + pi * (in_day - 50400.0) / 43200.0" "longitude + pi * ((in_day - 50400.0) / 43200.0)"
try FieldIonosphere $m "p[n][m] * turns[m].1 * self.cos[n][m] + p[n][m]" "p[n][m] * (turns[m].1 * self.cos[n][m]) + p[n][m]"
try FieldIonosphere $m "p[n][m] * turns[m].1 * self.cos[n][m] + p[n][m] * turns[m].0 * self.sin[n][m]); }" "p[n][m] * self.cos[n][m] * turns[m].1 + p[n][m] * self.sin[n][m] * turns[m].0); }"
try FieldIonosphere $m "larger(0.0, content) /" "content /"
try FieldIonosphere $m "Triple([x - from.x, y - from.y, z - from.z])" "Triple([x, y, z])"
try FieldIonosphere $m "[1.0, 1.0e6]" "[1.0, 1.0e7]"
try FieldIonosphere $m "from, None) else { return Ok(T::ZERO) };" "from, None) else { return None };"
try FieldIonosphere $m "if file.slanted { content } else { content * field_slant(" "if false { content } else { content * field_slant("
try FieldIonosphere $m "= FieldGeodetic::normalized(latitude, longitude, T::ZERO);" "= FieldGeodetic { latitude, longitude, altitude: T::ZERO };"
try FieldIonosphere $m "maps.map(|m| date.since_epoch(m.date))" "maps.map(|m| T::from(date.since_epoch(m.date).value()))"
try FieldIonosphere $m "(dt[0] * c[1] - dt[1] * c[0]) / (dt[0] - dt[1])" "(dt[0] * c[1] - dt[1] * c[0]) * (dt[0] - dt[1]).inverse()"
try FieldIonosphere $m "<= dt[1].value().abs() { 0 }" "< dt[1].value().abs() { 0 }"
try FieldIonosphere $m "normalize_angle(dt[i] * TURN + longitude, T::ZERO)" "normalize_angle(longitude + dt[i] * TURN, T::from(0.1))"
try FieldIonosphere $m "(dy0 * z11 - dy1 * z10) * dx0" "(dy0 * z11 * dx0 - dy1 * z10 * dx0)"
m=src/ionosphere/mod.rs
try FieldIonosphere $m "if x.value() < c { c.into() }" "if x.value() < c { x - x.value() + c }"
CASES="1500 NeQuick"
m=src/ionosphere/nequick/partials.rs
try FieldIonosphere $m "clip_exp(T::from(steepness) * x)" "clip_exp(x * steepness * (1.0 + 3e-16))"
try FieldIonosphere $m "if x.value() > 80.0 { T::from(5.5406E34) }" "if x.value() > 8.0 { T::from(5.5406E34) }"
try FieldIonosphere $m "(T::combine([s0, c0], [c, s]), T::combine([c0, -s0], [c, s]))" "(s0 * c + c0 * s, T::combine([c0, -s0], [c, s]))"
try FieldIonosphere $m "let part = |k: usize| Terms::new(day.month, &day.turns, low.nth(k), high.nth(k));" "let part = |k: usize| Terms::new(day.month, &day.turns, if k == 0 { low.nth(k) } else { 0.0 }, high.nth(k));"
try FieldIonosphere $m "(1..T::COUNT).any(|k| high.nth(k) != 0.0)" "(1..T::COUNT.min(5)).any(|k| high.nth(k) != 0.0)"
try FieldIonosphere $m "powers[i] = sine.product(powers[i - 1]);" "powers[i] = if i == 3 { powers[2] } else { sine.product(powers[i - 1]) };"
try FieldIonosphere $m "(c.product(cos), c.product(sin))" "(c.product(cos), c.product(cos))"
try FieldIonosphere $m "c = c.product(cosine);" "c = cosine;"
try FieldIonosphere $m "let hm_f1 = (hm_f2 + T::from(HM_E)) * 0.5;" "let hm_f1 = T::from(hm_f2.value() + HM_E) * 0.5;"
try FieldIonosphere $m "nm_f2 / slope * 0.385" "nm_f2 * 0.385 / slope"
try FieldIonosphere $m "k * k * level.sqrt() * Scalar::cos(effective).pow(0.6)" "k * (k * level.sqrt()) * Scalar::cos(effective).pow(0.6)"
try FieldIonosphere $m "if fo_e.value() >= 1e-30 {" "if fo_e.value() >= 1e30 {"
try FieldIonosphere $m "Real::copysign(u.atan2(v), latitude1)" "u.atan2(v)"
try FieldIonosphere $m "receiver.altitude + RE, satellite.altitude + RE" "T::from(receiver.altitude.value()) + RE, satellite.altitude + RE"
try FieldIonosphere $m "s_rec * s_sat + c_rec * c_sat * cl)" "s_rec * s_sat + c_rec * (c_sat * cl))"
try FieldIonosphere $m "if self.perigee.value() < 1.0e-3 {" "if self.perigee.value() < 1.0e5 {"
try FieldIonosphere $m "Ok((b + (b - a) / 15.0) * 1.0e-16)" "Ok((b + (b - a) / T::from(15.0)) * 1.0e-16)"
try FieldIonosphere $m "(b + (b - a) / 15.0) / 1.0e16" "(b + (b - a) / 15.0) * 1.0e-16"
try FieldIonosphere $m "sum * 0.5 * step" "sum * 0.5 * step.value()"
try FieldIonosphere $m "at_most(((modip * c + b) * modip + a).at_least(0.0), 400.0)" "(modip * c + b) * modip + a"
try FieldIonosphere $m "if modip.value().is_nan() {" "if false {"
unset CASES
# air density and the geoid with derivatives, for all types of numbers
CASES=1200
m=src/atmosphere/gradient/mod.rs
try FieldEnvironment $m "self.field_density(earth, ellipsoid, date, fixed, to_earth, seasons)" "self.field_density(earth, ellipsoid, date, p, to_earth, seasons)"
try FieldEnvironment $m "{ to_earth.plain().field_position(p) }" "{ to_earth.position(p) }"
try FieldEnvironment $m "Ok(to_earth.position(e.field_position_in(Center::Sun, BodyFrame::GCRF, date)?))" "Ok(to_earth.position(Triple::fixed(e.field_position_in(Center::Sun, BodyFrame::GCRF, date)?.plain())))"
try FieldEnvironment $m "let hour_angle = (y * sx - x * sy).atan2(x * sx + y * sy) + PI" "let hour_angle = (y * sx - x * sy).atan2(x * sx + y * sy)"
try FieldEnvironment $m "altitude - *altitude) / -scale).exp()" "altitude - *altitude) * (-1.0 / *scale)).exp()"
try FieldEnvironment $m "at.date.shift + date.since(day.midnight)" "T::from(at.date.shift.value()) + date.since(day.midnight)"
try FieldEnvironment $m "sec / 3600.0 + longitude / 15.0;" "(sec / 240.0 + longitude) / 15.0;"
try FieldEnvironment $m "let solar_time = solar_time - (solar_time.value() / 24.0).floor() * 24.0;" ""
try FieldEnvironment $m "altitude: p.altitude / 1000.0 }" "altitude: p.altitude * 0.001 }"
try FieldEnvironment $m "(date.shift + in_day.to_f64()) / JULIAN_DAY" "(date.shift + in_day.to_f64()) * (1.0 / JULIAN_DAY)"
try FieldEnvironment $m "let day = mjd.value().floor();" "let day = mjd.value().round();"
try FieldEnvironment $m "(mjd - day) * JULIAN_DAY" "(T::from(mjd.value()) - day) * JULIAN_DAY"
try FieldEnvironment $m "p, hour_angle, indices)" "p, T::from(hour_angle.value()), indices)"
try FieldEnvironment $m ".position(p), Triple::ZERO).1" ".position(p), p).1"
try FieldEnvironment $m "from_earth.at_rest().static_inverse().position(p)" "p"
try FieldEnvironment $m "if height > ALT_RHO[ALT_RHO.len() - 1][0] { return Ok(T::ZERO); }" ""
try FieldEnvironment $m "if height < ALT_RHO[0][0] { return Err(too_low(height, ALT_RHO[0][0])); }" "if height < ALT_RHO[0][0] { return Ok(T::ZERO); }"
try FieldEnvironment $m "half2 * half.pow(exponent - 2.0)" "half.pow(exponent)"
try FieldEnvironment $m "if day.value().abs() <= f64::from_bits(1) { return Ok(night); }" "if day.value() < 0.5 { return Ok(night); }"
try FieldEnvironment $m "T::from(high[k] / low[k]).power(part)" "(part * (crate::math::fast::log(high[k]) - crate::math::fast::log(low[k]))).exp()"
m=src/atmosphere/gradient/jacchia_bowman.rs
try FieldEnvironment $m "if altitude.value() < 90000.0 { return Err(too_low(altitude.value(), 90000.0)); }" ""
try FieldEnvironment $m "Real::abs(lat - sun_lat) * 0.5" "(lat - sun_lat).square().sqrt() * 0.5"
try FieldEnvironment $m "(hour_angle + 0.75049158).sin() * 0.10471976" "(hour_angle + 0.75049158).sin() * 0.1047198"
try FieldEnvironment $m "let below = if km.value() < 500.0" "let below = if km.value() <= 500.0"
try FieldEnvironment $m "let to = if km.value() < 105.0" "let to = if km.value() <= 105.0"
try FieldEnvironment $m "(mean_90 * t2)" "mean_90 / t2"
try FieldEnvironment $m "day_of_year(mjd), km, i)" "day_of_year(T::from(mjd.value())), km, i)"
try FieldEnvironment $m "self.t = T::ZERO;" ""
try FieldEnvironment $m "c.square() * c.sqrt()" "c.pow(2.5)"
try FieldEnvironment $m "let phase = phase - phase.value().floor();" ""
try FieldEnvironment $m "if km.value() >= 1500.0 { return" "if km.value() >= 1600.0 { return"
try FieldEnvironment $m "if size.value() > 1.0e-6 { wave * size }" "if true { wave * size }"
try FieldEnvironment $m "a = b * T::from(0.8) + c2()" "a = b / 1.25 + c2()"
m=src/atmosphere/gradient/dtm2000.rs
try FieldEnvironment $m "if altitude.value() < 120000.0 { return Err(too_low(altitude.value(), 120000.0)); }" ""
try FieldEnvironment $m "(BASE + RADIUS))" "(BASE + RADIUS) * (1.0 + 3e-16))"
try FieldEnvironment $m "(c * 5.5 * p50 - p40 * 2.5) / 3.0" "(c * 5.5 * p50 - p40 * 2.5) * (1.0 / 3.0)"
try FieldEnvironment $m "(c.square(), s * s)" "(c * c, s.square())"
try FieldEnvironment $m "longitude - -1.2392" "T::from(longitude.value()) - -1.2392"
try FieldEnvironment $m "(85, p20 * b)" "(85, p20 * b * 1.0001)"
m=src/atmosphere/gradient/msis.rs
try FieldEnvironment $m "if lowest { d2 * q * q } else { d2 * q.square() }" "d2 * q.square()"
# only last bits of derivatives of second order near the ground
CASES=20000
try FieldEnvironment $m "if lowest { x * x } else { x.square() }" "x.square()"
CASES=1200
try FieldEnvironment $m "if alt.value() > ZMIX {" "if alt.value() > 62.0 {"
try FieldEnvironment $m "if y.value() < -10.0 { dd }" "if y.value() < -9.0 { dd }"
try FieldEnvironment $m "if ground.value() < ZN2[0] {" "if ground.value() <= ZN2[0] {"
try FieldEnvironment $m "(self.magnetic, self.faded) = (ap, faded);" "(self.magnetic, self.faded) = (apd, faded);"
try FieldEnvironment $m "(sec - p[79]) * SEC" "(T::from(sec.value()) - p[79]) * SEC"
m=src/geoid.rs
try FieldEnvironment $m "p.altitude - self.under(&p, work)" "p.altitude + self.under(&p, work)"
try FieldEnvironment $m "p.altitude + self.under(p, work)" "T::from(p.altitude.value()) + self.under(p, work)"
try FieldEnvironment $m "FieldLine::through(line.origin, line.at_fixed(1.0e6))" "Some(*line)"
try FieldEnvironment $m "let close = to_body.map_or(close, |t| t.position(close));" ""
try FieldEnvironment $m "if line.abscissa(close).value() < 0.0 {" "if false {"
try FieldEnvironment $m "const LOWEST: f64 = -150.0;" "const LOWEST: f64 = -100.0;"
try FieldEnvironment $m "const HIGHEST: f64 = 100.0;" "const HIGHEST: f64 = 150.0;"
try FieldEnvironment $m "-d2 + radius * radius" "-d2 * (1.0 + 3e-16) + radius * radius"
try FieldEnvironment $m "relative: 1.0e-14, absolute: 1.0e-6" "relative: 1.0e-13, absolute: 1.0e-4"
try FieldEnvironment $m "if low.value() < 0.0 { T::ZERO }" "if low.value() < 1.0e12 { T::ZERO }"
# tables in the form of those of the IERS conventions, and the names of files
CASES=1200
m=src/iers/polynomial.rs
try IersTables $m 'Self::ArcSeconds => fast::to_radians(1.0 / 3600.0)' 'Self::ArcSeconds => 4.8481368110953e-6'
try IersTables $m 'Self::MicroArcSeconds => fast::to_radians(1.0 / 3_600_000_000.0)' 'Self::MicroArcSeconds => 1.0e-3 * (1.0e-3 * fast::to_radians(1.0 / 3600.0))'
try IersTables $m 'sign * (value * unit.unwrap_or(self.unit).factor())' 'sign * (value * self.unit.factor())'
try IersTables $m 'all[power as usize] = coefficient;' 'all[power as usize] += coefficient;'
try IersTables $m '&["-", "\u{2212}"]' '&["-"]'
try IersTables $m '['\''-'\'', '\''+'\'', '\''\u{2212}'\'']' '['\''-'\'', '\''+'\'']'
try IersTables $m 'if end == 0 { return (1, after); }' 'if end == 0 { return (0, after); }'
try IersTables $m '&["″", "'\'''\''", "\""]' '&["″", "'\'''\''"]'
try IersTables $m 'matches!(c, '\'' '\'' | '\''\t'\''..='\''\r'\'')' 'matches!(c, '\'' '\'')'
try IersTables $m 'all.wrapping_mul(10).wrapping_add(d as i32)' 'd as i32 + 0 * all'
m=src/iers/arguments.rs
try IersTables $m '["l", "l'\''", "F", "D", "Ω", "LMe", "LVe", "LE", "LMa", "LJ"' '["l", "l'\''", "F", "D", "Ω", "LMe", "LE", "LVe", "LMa", "LJ"'
try IersTables $m 'if found[5].is_none() { found[5..].fill(Some(vec![0.0])); }' 'if found[5].is_none() { found[5] = Some(vec![0.0]); }'
try IersTables $m '{ found[k] = Some(polynomial); }' '{ found[k].get_or_insert(polynomial); }'
try IersTables $m '*rate = polynomial_rate(c, all.tc);' '*rate = polynomial_rate(c, 0.0);'
try IersTables $m '(sidereal.angle[0], sidereal.rate[0])' '(sidereal.angle[0], 0.0)'
try IersTables $m 'text.find(['\''\n'\'', '\''\r'\''])' 'text.find('\''\n'\'')'
try IersTables $m 'Arguments::sidereal(conventions, date, ut1_tai)' 'Arguments::sidereal(Conventions::Iers2010, date, ut1_tai)'
m=src/iers/poisson.rs
try IersTables $m 'if fields[0].parse::<i32>().map_err(|_| unchecked("cannot read its number"))? != *n' 'if false && fields[0].parse::<i32>().map_err(|_| unchecked("cannot read its number"))? != *n'
try IersTables $m 'amplitudes.push((degree as usize + d, pair));' 'amplitudes.push((d, pair));'
try IersTables $m '*value = factor * fields[k - 1]' '*value = 1.0 * fields[k - 1]'
try IersTables $m 'if amplitudes.is_empty() { continue; }' ''
try IersTables $m 'else if count != announced { return' 'else if false && count != announced { return'
try IersTables $m "(announced <= 0 || count == announced)" "(true || count == announced)"
try IersTables $m '*m = m.wrapping_neg(); }' '*m = *m; }'
try IersTables $m '|| number != doodson_number(other)' ''
try IersTables $m 'for (a, b) in all[degree].iter_mut().zip(amplitudes) { *a += b; }' 'all[degree] = amplitudes;'
try IersTables $m 'else if none(&[2, 12, 13, 14]) { &[1, 3, 4, 5, 6, 7, 8, 9, 10, 11] }' 'else if none(&[2, 12, 13, 14]) { &[11, 10, 9, 8, 7, 6, 5, 4, 3, 1] }'
try IersTables $m 'else if m[0] != 0 { &[0, 1, 2, 3, 4, 5] }' 'else if m[0] != 0 { &[1, 2, 3, 4, 5] }'
try IersTables $m 's_rate * at.tc + j as f64 * a[0]' 's_rate * at.tc + (j + 1) as f64 * a[0]'
try IersTables $m '(s_rate - c * rate) * sin + (c_rate + s * rate) * cos' '(c_rate + s * rate) * cos + (s_rate - c * rate) * sin * 1.0000000000000002'
try IersTables $m '*low += (*high - h1) + (x - x1);' ''
try IersTables $m 'sum[0] + (sum[1] + polynomial(p, at.tc))' 'sum[0] + sum[1] + polynomial(p, at.tc)'
try IersTables $m 'polynomial(&self.polynomial, at.tc) + (sum[0] + sum[1])' 'polynomial(&self.polynomial, at.tc) + sum[0] + sum[1]'
try IersTables $m 'java_map::order(keys.iter().copied()).into_iter().filter_map' '(0..keys.len()).filter_map'
try IersTables $m '!(-64..64).contains(&m)' '!(-63..64).contains(&m)'
try IersTables $m 'if shift > 57' 'if shift > 50'
try IersTables $m 'if k == all.len() { 1 } else { 2 }' '1'
try IersTables $m 'matches!(a.len(), 2 | 3)' 'matches!(a.len(), 2)'
try IersTables $m 'trim_end_matches(|c: char| c.is_ascii_alphabetic() || is_blank(c))' 'trim_end_matches(|c: char| c.is_ascii_alphabetic())'
try IersTables $m 'let line = line.replace('\''\u{2212}'\'', "-");' 'let line = line.to_string();'
CASES=4000
m=src/context/names.rs
try DataNames $m 'fits(name, "itrf-versions?conf")' 'name == "itrf-versions.conf"'
try DataNames $m 'strip_prefix(if old { ":finals" }' 'strip_prefix(if old { "finals" }'
try DataNames $m '"eopc04_##_IAU2000" }, "eopc04"]' '"eopc04_##_IAU2000" }]'
try DataNames $m 'b"ivxlcdm"' 'b"ivxlc"'
try DataNames $m '!volume.is_empty() && ' ''
try DataNames $m 'strip_prefix("eigen").and_then(|rest| rest.strip_prefix(['\''-'\'', '\''_'\''])).and_then(|rest| rest.strip_suffix("_coef"))' 'strip_prefix("eigen").and_then(|rest| rest.strip_prefix('\''-'\'')).and_then(|rest| rest.strip_suffix("_coef"))'
try DataNames $m 'start.eq_ignore_ascii_case("egm")' '*start == "egm"'
try DataNames $m '(2..=4).contains(&y.len())' '(2..=5).contains(&y.len())'
try DataNames $m '"grim#_"' '"grim5_"'
try DataNames $m ' || rest == "dat" && s.len() > 4' ''
try DataNames $m '["lnx", "unx"]' '["lnx"]'
try DataNames $m 'matches!(y.len(), 4 | 5)' 'matches!(y.len(), 4)'
try DataNames $m 'fits(number, "4##")' 'fits(number, "###")'
try DataNames $m '"SWeather-", ' ''
try DataNames $m '"DTCFILE?TXT"' '"DTCFILE.TXT"'
try DataNames $m 'strip_prefix(['\''f'\'', '\''F'\''])' 'strip_prefix('\''F'\'')'
try DataNames $m 's.len() <= 12' 's.len() <= 11'
try DataNames $m '(6..=8).any(date)' '(6..=7).any(date)'
try DataNames $m 'rest.trim_start_matches('\''.'\'') == "N"' 'rest == ".N"'
try DataNames $m 'matches!(c, '\''\n'\'' | '\''\r'\'' | '\''\u{85}'\'' | '\''\u{2028}'\'' | '\''\u{2029}'\'')' 'matches!(c, '\''\n'\'' | '\''\r'\'')'
try DataNames $m 'matches!(c, '\''0'\'' | '\''a'\''..='\''x'\'')' 'matches!(c, '\''0'\''..='\''9'\'' | '\''a'\''..='\''x'\'')'
try DataNames $m 'n.is_empty() && one_line(n)' 'one_line(n)'
unset CASES
# where files come from: which is chosen, in which order they are read, and when a search ends
CASES=1000
m=src/data/places.rs
try DataPlaces $m "vec![Filter::Gzip, Filter::Unix, Filter::Hatanaka]" "vec![Filter::Gzip, Filter::Unix]"
try DataPlaces $m "self.order.extend(Self::default().order);" ""
try DataPlaces $m "self.order.push(Filter::Given(self.given.len()));" "self.order.insert(0, Filter::Given(self.given.len()));"
try DataPlaces $m "filter(|p| !p.as_os_str().is_empty())" "filter(|p| p.as_os_str() != \"?\")"
try DataPlaces $m "if !path.exists() {" "if false {"
try DataPlaces $m "if !path.is_dir() && !is_archive {" "if false {"
try DataPlaces $m "if !loaded.iter().any(|l| l == path) { loaded" "{ loaded"
try DataPlaces $m "{name}-truncated-after-line-{lines}" "{name}-truncated-after-{lines}"
try DataPlaces $m ".take(most)" ".take(most + 1)"
try DataPlaces $m "[line, \"\\n\"]" "[line, \"\"]"
m=src/data.rs
try DataPlaces $m "Ok(true) => return Ok(()), Ok(false) | Err(Stop::Unfit | Stop::Enough) => {}" "Ok(_) | Err(Stop::Unfit | Stop::Enough) => {}"
try DataPlaces $m "last.map_or(Ok(()), |why| Err(Stop::File(why)))" "Ok(())"
try DataPlaces $m "if self.done { break; }" ""
try DataPlaces $m "if is_archive(&name) { used.map(|_| true) } else { used }" "used"
try DataPlaces $m "if let Stop::Place(why) = e { Stop::File(why) } else { e }" "e"
try DataPlaces $m "a.0.encode_utf16().cmp(b.0.encode_utf16())" "a.0.cmp(&b.0)"
try DataPlaces $m "a.0.encode_utf16().cmp(b.0.encode_utf16())" "b.0.encode_utf16().cmp(a.0.encode_utf16())"
try DataPlaces $m "for (name, path) in entries { if !self.done {" "for (name, path) in entries { {"
try DataPlaces $m "if !entry.name.ends_with('/') && !self.done {" "if !entry.name.ends_with('/') {"
try DataPlaces $m "Err(Stop::File(why)) => self.last = Some(why)" "Err(Stop::File(_)) => {}"
try DataPlaces $m "Some(why) if !self.used =>" "Some(why) =>"
try DataPlaces $m "name.ends_with(\".zip\") || name.ends_with(\".jar\")" "name.ends_with(\".zip\")"
try DataPlaces $m "Search { wanted: |_: &str| false, parse: |_: &DataFile| Ok(()), keep: |_, ()| false, how, done: true, dead: Vec::new(), data: self }.places(&self.places)" "Ok(())"
try DataPlaces $m "|c| out = c).map_err(Stop::Place)" "|c| out = c).map_err(Stop::File)"
try DataPlaces $m "self.data.note(&file.path); " ""
# sets of data: the same files and values as those of Orekit's lazy contexts and factories
CASES=900
m=src/context/mod.rs
# that a file is read once shows only in the time that it takes, and in a test of this file
try DataSet $m "if self.like_orekit { Reading::like_orekit() } else { Reading::strict() }" "Reading::strict()"
try DataSet $m "if self.like_orekit { Reading::like_orekit() } else { Reading::strict() }" "Reading::like_orekit()"
m=src/context/times.rs
try DataSet $m "LeapSeconds::Usno, Arc::new(names::tai_utc)), (LeapSeconds::Iers, Arc::new(names::utc_tai_history))" "LeapSeconds::Iers, Arc::new(names::utc_tai_history)), (LeapSeconds::Usno, Arc::new(names::tai_utc))"
try DataSet $m ", (LeapSeconds::Agi, Arc::new(names::agi_leap_seconds))" ""
try DataSet $m "{ found = Some(utc); false }" "{ found = Some(utc); true }"
m=src/context/earths.rs
try DataSet $m "times: Arc::clone(times), files: Arc::new(files), longest_gap: 5.0" "times: Arc::clone(times), files: Arc::new(files), longest_gap: 50000.0"
try DataSet $m "+ tides as usize" ""
try DataSet src/data.rs "w[1].date.since(w[0].date) > longest_gap" "w[1].date.since(w[0].date) >= 6.0 * longest_gap"
m=src/context/bodies.rs
try DataSet $m "Arc::new(names::jpl), Arc::new(names::jpl_2021)" "Arc::new(names::jpl_2021), Arc::new(names::jpl)"
try DataSet $m ", Arc::new(names::inpop)" ""
try DataSet $m "map_err(Stop::File), |_, ()| true)" "map_err(Stop::File), |_, ()| false)"
m=src/bodies/files.rs
try DataSet $m "self.constants.get_or_insert_with(|| header.constants())" "&*self.constants.insert(header.constants())"
try DataSet $m "(1.4e11..=1.6e11)" "(1.0e9..=1.6e13)"
try DataSet $m "(80.0..=82.0)" "(8.0..=820.0)"
try DataSet $m "own.components = 6;" ""
try DataSet $m "(own.scale, own.tcb) = (Scale::Tcb, true);" ""
try DataSet $m "Some(c) => c.1 = value, None" "Some(_) => {} None"
try DataSet $m "(\"AU\", 2680), (\"EMRAT\", 2688)" "(\"AU\", 2680)"
try DataSet $m "others.extend(all.map(|track| (body, track)));" ""
try DataSet $m "if i == 11 { 2 } else { 3 }" "3"
m=src/context/gravity.rs
try DataSet $m "(GravityFormat::Icgem, Arc::new(names::icgem)), (GravityFormat::Shm, Arc::new(names::shm)), (GravityFormat::Egm, Arc::new(names::egm))" "(GravityFormat::Shm, Arc::new(names::shm)), (GravityFormat::Egm, Arc::new(names::egm)), (GravityFormat::Icgem, Arc::new(names::icgem))"
try DataSet $m "(GravityFormat::Grgs, Arc::new(names::grgs)), (GravityFormat::Sha, Arc::new(names::sha))" "(GravityFormat::Sha, Arc::new(names::sha)), (GravityFormat::Grgs, Arc::new(names::grgs))"
try DataSet $m "if enough(kept) { data.nothing(how).map_err(Stop::why)?; } else {" "{"
try DataSet $m "if enough(kept) { data.nothing(how).map_err(Stop::why)?; } else {" "if enough(kept) {} else {"
try DataSet $m "field.tides = TideSystem::of_egm(&file.path);" ""
try DataSet $m "|_, ()| !enough(*kept.borrow())" "|_, ()| true"
try DataSet $m "readers.push(TideReader { heights: None, kept: None });
                match" "match"
try DataSet $m "Err(why) => { if how.is_strict() { readers.clear(); } return" "Err(why) => { readers.clear(); return"
try DataSet $m "if fits(kept) { data.nothing(how).map_err(Stop::why)?; } else {" "if fits(kept) {} else {"
try DataSet $m "|_, ()| !fits(*kept.borrow())" "|_, ()| true"
try DataSet $m "return Err(Stop::Unfit);" ""
try DataSet $m "{ all = found; false }" "{ all = found; true }"
try DataSet $m "Some(read_amplitudes(&file.text())).filter(|a| !a.is_empty())" "Some(read_amplitudes(&file.text()))"
m=src/propagation/icgem/limited.rs
try DataSet $m "path.contains(\"2008\")" "path.contains(\"1996\")"
try DataSet $m "if path.contains(\"zerotide\") { Self::ZeroTide } else if" "if"
try DataSet $m "else if path.contains(\"tidefree\") { Self::TideFree } " ""
try DataSet $m "if i == 0 && (cs[0].is_nan() || cs[0] == 0.0) { cs[0] = 1.0; }" ""
try DataSet $m "for x in cs { if x.is_nan() { *x = 0.0; } }" ""
try DataSet $m "order: order.min(degree)" "order: self.order"
try DataSet $m "(true, false) => file.scaled(|x, f| x * f)" "(true, false) => file.scaled(|x, f| x / (1.0 / f))"
m=src/context/magnetic.rs
try DataSet $m "self.igrf.get(|| self.read(0))" "self.igrf.get(|| self.read(1))"
try DataSet $m "{ found = Some(models); false }" "{ found = Some(models); true }"
m=src/context/weather.rs
try DataSet $m "all.check_fluxes()?;" ""
try DataSet $m "how), how), |_, ()| true)" "how), how), |_, ()| false)"
try DataSet src/atmosphere/forecast.rs "if self.months.is_empty() { Err(other()) }" "if false { Err(other()) }"
try DataSet src/atmosphere/solar.rs "        read?;
        if !whole" "        if !whole"
try DataSet src/atmosphere/weather.rs "        read?;
        if !whole" "        if !whole"
try DataSet src/atmosphere/weather.rs "self.days.dedup_by_key(|d| d.date);" "self.days.reverse(); self.days.sort_by_key(|d| d.date); self.days.dedup_by_key(|d| d.date);"
try DataSet src/context/earths.rs "From { longest_gap: seconds, ..f }" "From { ..f }"
try DataSet src/context/earths.rs "|name, format| files(name, conventions, format)" "|name, format| names::orientation(name, conventions, format)"
try DataSet src/bodies/files.rs "start <= to && from.since(start) <= self.duration + 0.001" "start <= to && start >= from"
# what only few sets show, most of those with many damaged files: each error with one that does
CASES="1 2009027"
try DataSet src/bodies/files.rs "if left.iter().any(|at| at.archive == file.at.archive) { continue; }" ""
CASES="1 2010997 seed=5"
try DataSet src/bodies/files.rs 'if ![0, 8].iter().all(|&at| is_day(record.double(at))) { return Ok(Some(Error::refused("a record whose dates are no days"))); }' ""
CASES="1 2006642"
try DataSet src/bodies/files.rs "Ending::Cut(_) => true," "Ending::Cut(_) => fault == Some(Fault::Place),"
CASES="1 2001895"
try DataSet src/bodies/files.rs "Ending::Next(_) => fault != Some(Fault::File) }" "Ending::Next(_) => true }"
CASES="1 2009415"
try DataSet src/bodies/files.rs "if place && file.at.archive.is_none() { ends = true; break; }" ""
CASES="1 2009672"
try DataSet src/bodies/files.rs "            outside[id] = true;" "            return Err(bad(\"outside\"));"
CASES="1 2004965"
try DataSet src/context/bodies.rs "files.end_archives(&dead);" ""
CASES="1 2012305"
try DataSet src/bodies/files.rs "file.reads(around(date)[1]) > k && " ""
CASES="1 2009147 seed=5"
try DataSet src/bodies/files.rs "Some(read).filter(|_| first < last)" "Some(read)"
CASES="1 2006565"
try DataSet src/bodies/files.rs "for place in 0..=self.read.iter().map(|f| f.at.place).max()? {" "for place in 0..=self.read.iter().map(|f| f.at.place).max()?.min(0) {"
CASES="1 2005354"
try DataSet src/data.rs "if read.is_ok() { return Err(Stop::Place(why.clone())); }" ""
CASES="1 2010073 seed=7"
try DataSet src/data.rs "if next && matches!(used, Err(Stop::File(_))) { all.add(used)?; break; }" ""
CASES="1 2002188 seed=7"
try DataSet src/data.rs "self.damage.is_none() && self.ending == Ending::Fine }" "self.damage.is_none() }"
CASES="1 2012706"
try DataSet src/propagation/icgem/limited.rs "fill(i, &mut varying.parts[part].base);" ""
CASES="1 2006253"
try DataSet src/atmosphere/solar.rs ".or_else(|e| how.break_off(e).ok_or(()))" ".or_else(|_| Err(()))"
CASES="1 2003258 seed=7"
try DataSet src/atmosphere/weather.rs "if let Some(error) = impossible { return" "if let Some(error) = false { return"
CASES="1 2004673 seed=7"
try DataSet src/atmosphere/weather.rs "if !whole { return Ok(()); }" ""
CASES="1 1879"
try DataSet src/atmosphere/solar.rs "self.span = Some([first.0, last.0]);" "self.span.get_or_insert([first.0, last.0]);"
CASES="1 2002354"
try DataSet src/frames/eop.rs "*v = number;" "if number.parse::<f64>().is_err() { return Err(self.how.end(self.n, \"bad number\")); } *v = number;"
CASES="1 2006875"
try DataSet src/bodies/files.rs "bytes.len() < 2860 || Header::size(bytes).1.is_some_and(|n| 2 * n > bytes.len())" "Header::new(bytes).is_err()"
CASES="1 2010002"
try DataSet src/bodies/files.rs "f.fault == Some(Fault::Place) && f.dates == always &&" "false && f.dates == always &&"
CASES="1 2004740"
try DataSet src/bodies/files.rs "if name.is_empty() || self.size" "if self.size"
CASES="1 407"
try DataSet src/bodies/files.rs "all[k].starts[piece].0 = just_after(start);" ""
CASES="1 3000002"
try DataSet src/bodies/files.rs "r.iter().all(|&t| t > to)" "r[0] > to"
CASES="1 2008385"
try DataSet src/bodies/files.rs "let [mut first, mut last] = [1.0e15, -1.0e15].map(|t| Epoch::J2000.shifted(t));" "let (mut first, mut last) = (end, start);"
CASES="1 2002081"
try DataSet src/propagation/icgem.rs "Ok(day) => day, Err(e) => return how.break_off(e) };" "Ok(day) => day, Err(_) => return None };"
CASES="1 3000007"
try DataSet src/bodies/files.rs "(file.dates != always, why)" "(why.is_none(), why)"
CASES="1 1122"
try DataSet src/data.rs "return Err(Stop::Enough); }" "return Ok(()); }"
CASES="1 4703"
try DataSet src/context/weather.rs "all.check()?;" ""
CASES="1 2009532"
try DataSet src/bodies/files.rs "while self.goes_on(body, &mut kept) {}" ""
CASES="1 2005480"
try DataSet src/bodies/files.rs "[1.0, 2.0].map(|k| [last," "[1.0, 1.0].map(|k| [last,"
CASES="1 2003465"
try DataSet src/bodies/files.rs "[1.0, 2.0].map(|k| [last," "[2.0, 2.0].map(|k| [last,"
CASES="1 3000005"
try DataSet src/bodies/files.rs "spans.push([first.shifted(-(other.0.since(first) / n as f64)), first]);" ""
CASES="1 2007717 seed=8"
try DataSet src/bodies/files.rs "last.shifted(step * k)" "last.shifted(step * k + 1.0)"
CASES="1 2002005"
try DataSet src/bodies/files.rs "< 1.5 * a.1)" "< 1.5 * a.1 && false)"
CASES="1 2010265"
try DataSet src/bodies.rs "from.0 + scale.offset_from_tai(from) + noon" "TimeOffset { seconds: (from.0 + scale.offset_from_tai(from) + TimeOffset { seconds: 0, attos: 500_000_000_000_000_000 }).seconds, attos: 0 } + noon"
CASES="1 2007031 seed=7"
try DataSet src/context/gravity.rs "if reader.format == GravityFormat::Sha { [usize::MAX; 2] } else { [degree, order] }" "[degree, order]"
CASES="1 2009461"
try DataSet src/propagation/icgem.rs "if !place.is_nan() && *place != 0.0 {" "if false {"
CASES="1 2001337 seed=7"
try DataSet src/bodies/files.rs "good.iter().any(|at| left.iter().all(|l| l.archive != at.archive))" "!good.is_empty()"
CASES="1 2006315 seed=7"
try DataSet src/bodies/files.rs "if why.is_some() && !cut" "if why.is_some()"
CASES="1 2934"
try DataSet src/bodies/files.rs "self.is_needed(span) && self.reads(span[1]) == self.records.len()" "self.is_needed(span)"
CASES="1 2006884"
try DataSet src/propagation/icgem/formats.rs "Ok(date) => date, Err(e) => return how.break_off(e) };" "Ok(date) => date, Err(_) => return None };"
CASES="1 2008639"
try DataSet src/propagation/icgem/formats.rs "if words.len() == 4 && !line.ends_with(blank) || !is_count(found) { return None; }" "if words.len() == 4 || !is_count(found) { return None; }"
CASES="1 5642"
try DataSet src/bodies/files.rs "Ending::Fine => fault == Some(Fault::Place)," "Ending::Fine => false,"
CASES="1 2002862 seed=7"
try DataSet src/bodies/files.rs "let enough = first < start && last > end;" "let enough = false;"
CASES="1 2006260 seed=7"
try DataSet src/context/bodies.rs "if how.problems().len() > before {" "if false {"
CASES="1 2190"
try DataSet src/bodies/files.rs "self.fault.filter(|_| self.is_needed(span) && " "self.fault.filter(|_| "
CASES="1 2648"
try DataSet src/bodies/files.rs "self.without_errors();" ""
CASES="1 5257"
try DataSet src/bodies/files.rs "without_lonely(all);" ""
CASES="1 2588"
try DataSet src/bodies/files.rs "if from < first { return Ok(Some(Error::new(Orekit::OutOfRangeEphemeridesDateBefore, [from.into(), first.into(), last.into(), first.since(from).into()]))); }
        if to > last { return" "if from < first { return"
CASES="1 5815"
try DataSet src/context/bodies.rs "file.damage.is_some(), how)" "false, how)"
CASES="1 2086"
try DataSet src/context/bodies.rs "files.add_like_orekit(file.records()" "files.add_like_orekit(&file.content"
CASES="1 1132"
try DataSet src/bodies/files.rs "order.sort_by_key(|&i| self.starts[i].0);" ""
CASES="1 2006581"
try DataSet src/context/gravity.rs "most, orders, reader.missing, how)" "most, orders, false, how)"
CASES="1 2009399"
try DataSet src/context/gravity.rs "Stop::File(why) if breaks => Stop::Place(why), e => e" "e => e"
CASES="1 2005823 seed=7"
try DataSet src/atmosphere/forecast.rs "if read.is_ok() && whole {" "if read.is_ok() {"
CASES="1 1958"
try DataSet src/atmosphere/forecast.rs "if read.is_ok() && whole {" "if whole {"
CASES="1 2001738 seed=7"
try DataSet src/atmosphere/solar.rs "if !whole { return Ok(()); }" ""
CASES="1 2000796"
try DataSet src/propagation/icgem/formats.rs "few.entry((at.0, at.1, drift)).or_insert([f64::NAN; 2])" "few.entry((at.0, at.1, drift)).insert_entry([f64::NAN; 2]).into_mut()"
CASES="1 3000008"
try DataSet src/propagation/icgem.rs "bytes.max(800_000)" "bytes"
CASES=20
try Body src/bodies.rs "if at_end && let" "if let"
unset CASES
# clocks whose terms are parameters, several thousand for the rare ones
unset CASES
CASES=3000
m=src/clocks/named.rs
try ClockParameters $m '1 => "-clock-drift"' '1 => "-clock-rate"'
try ClockParameters $m 'format!("-clock-term-{term}")' 'format!("-clock-term-{}", term + 1)'
try ClockParameters $m "1.0 / 1024.0" "1.0 / 1000.0"
try ClockParameters $m '"a0", 0.0, SCALE, Driver::FREE' '"a0", 0.0, 1.0, Driver::FREE'
try ClockParameters $m "SCALE, Driver::FREE).with(offset)" "SCALE, Driver::POSITIVE).with(offset)"
try ClockParameters $m "found.filter(|_| self.varies)" "found"
try ClockParameters $m "Clock::Constant(term(*id, false))" "Clock::Constant(term(*id, true))"
try ClockParameters $m "if !self.has_dates() { return Err(super::undated()); }" ""
try ClockParameters $m "if !self.has_dates() { return Err(super::undated()); }
        self.offset_at" "if !self.has_dates()"
try ClockParameters $m '    /// The same with derivatives, see [`Clock::offset_with_derivatives`].
    pub fn offset_with_derivatives<const N: usize>(&self, at: &When<Gradient<N>>, variable: &impl Fn(&Term) -> Gradient<N>) -> Result<Offset<Gradient<N>>, Error> {
        self.clock.offset_with_derivatives(at, variable).map_err(|why| self.named(why, None))
    }

    /// The error with the name of the parameter that it is about.
    #[cold]
    fn named(&self, why: Error, date: Option<Epoch>) -> Error {
        if !why.is(Orekit::NoReferenceDateForParameter) { return why; }
        let name = self.clock.undated_at(date, &mut 0).and_then(|i| self.names.get(i));
        name.map_or(why, |name| Error::new(Orekit::NoReferenceDateForParameter, [name.as_str().into()]))' '    /// The same with derivatives, see [`Clock::offset_with_derivatives`].
    pub fn offset_with_derivatives<const N: usize>(&self, at: &When<Gradient<N>>, variable: &impl Fn(&Term) -> Gradient<N>) -> Result<Offset<Gradient<N>>, Error> {
        self.clock.offset_with_derivatives(at, variable).map_err(|why| self.named(why, None))
    }

    /// The error with the name of the parameter that it is about.
    #[cold]
    fn named(&self, why: Error, date: Option<Epoch>) -> Error {
        if !why.is(Orekit::NoReferenceDateForParameter) { &mut 0).and_then(|i| self.names.get(i));
        name.map_or(why, |name| Error::new(Orekit::NoReferenceDateForParameter, true.into()]))'
try ClockParameters $m "self.named(why, None))
    }

    /// The error with the name of the parameter that it is about.
    #[cold]
    fn named(&self, why: Error, date: Option<Epoch>) -> Error {
        if !why.is(Orekit::NoReferenceDateForParameter) { return why; }
        let name = self.clock.undated_at(date, &mut 0)" "self.named(why, None))
    }

    /// The error with the name of the parameter that it is about.
    #[cold]
    fn named(&self, why: Error, date: Option< self.clock.undated_at(date, &mut 0)"
try ClockParameters $m "self.clock.undated_at(date, &mut 0).and_then(|i| self.names.get(i));
        name.map_or(why, |name| Error::new(Orekit::NoReferenceDateForParameter, [name.as_str().into()]))" "self.clock.undated_at(date, &mut 0).and_then(|i| self.names.get(i));
        name.map_or(why, |name| Error::new(Orekit::NoReferenceDateForParameter, [name.as_str().any()]))"
try ClockParameters $m "reference.is_none() && terms.len() != 1" "reference.is_none() && terms.len() > 1"
try ClockParameters $m "reference.unwrap_or(Epoch::J2000_TAI)" "reference.unwrap_or(Epoch::J2000)"
try ClockParameters $m "first.strip_suffix(&term_suffix(0)).unwrap_or(first)" "first.strip_suffix(&term_suffix(0)).unwrap_or(\"\")"
try ClockParameters $m "if term > 2 {" "if term > 3 {"
try ClockParameters $m ".as_str())))" ".ends_with())))"
try ClockParameters $m "fit.next().filter(|_| term > 2 || fit.next().is_none())" "fit.next()"
try ClockParameters $m "terms.first().and_then(|&id| all[id].reference_date)" "terms.last().and_then(|&id| all[id].reference_date)"
try ClockParameters $m "terms.first().map(|&id| all[id].validity)" "terms.first().map(|&id| [all[id].validity[0], all[id].validity[0]])"
try ClockParameters $m "Ok([a.max(c), b.min(d)])" "Ok([a, b.min(d)])"
# the clocks, offsets and shifts of stations and satellites as parameters of measurements; only corrections look at the limits
unset CASES
CASES=3000
m=src/measurements/participants.rs
try NamedMeasurement $m 'format!("sat-{number}")' 'format!("sat{number}")'
try NamedMeasurement $m '["East", "North", "Zenith"]' '["North", "East", "Zenith"]'
try NamedMeasurement $m '0.0, 1.0, Driver::FREE' '0.0, 2.0, Driver::FREE'
try NamedMeasurement $m 'EarthShift::SCALE, limits' '1e-6, limits'
try NamedMeasurement $m 'of(offset, [-PI, PI])' 'of(offset, Driver::FREE)'
try NamedMeasurement $m 'pair("polar-offset-X", "polar-drift-X"), pair("polar-offset-Y", "polar-drift-Y")' 'pair("polar-offset-Y", "polar-drift-Y"), pair("polar-offset-X", "polar-drift-X")'
# in other cases this one gives angles the limits of other parameters, which ends in an exception
CASES="3000 250" try NamedMeasurement $m '[&self.clock.parameters()[..], self.offset.as_ref().map_or(&[], |o| o),' '[self.offset.as_ref().map_or(&[][..], |o| o), &self.clock.parameters()[..],'
try NamedMeasurement $m 'pole: [drift(2), drift(4)]' 'pole: [drift(4), drift(2)]'
try NamedMeasurement $m 'all[ids[k]].reference_date.unwrap_or' 'all[ids[0]].reference_date.unwrap_or'
try NamedMeasurement $m '{ *limits = all[*id].limits(); }
        for' '{ let _ = (limits, id); }
        for'
try NamedMeasurement $m '{ *limits = all[*id].limits(); }
        Now' '{ let _ = (limits, id); }
        Now'
try NamedMeasurement $m 'Role::Observer => [6, 16], Role::Second => [12, 22]' 'Role::Observer => [6, 22], Role::Second => [12, 16]'
try NamedMeasurement $m 'Role::Observer => [6, 16], Role::Second => [12, 22]' 'Role::Observer => [12, 16], Role::Second => [6, 22]'
try NamedMeasurement $m 'found[offset + k] = number(&all[*id]);' 'found[offset + 2 - k] = number(&all[*id]);'
try NamedMeasurement $m 'station.with_clock(self.clock()).within(&self.limits)' 'station.within(&self.limits)'
m=src/measurements/correction/atmosphere.rs
try NamedMeasurement $m "if let Clock::Model(model, _) = station.clock { collect(numbers, model.bias.as_ref().map_err(Error::clone)?.found, sign * none(slope.v)); }" "for number in station.clock.variables() { collect(numbers, Some(number), sign * none(slope.v)); }"
m=src/measurements.rs
try NamedMeasurement $m "Self::Model(model, _) => Self::Model(model, now.others)" "Self::Model(model, others) => Self::Model(model, others)"
try NamedMeasurement $m "Self::Model(model, others) => model.offset(date, others).map(|o| o.rate)" "Self::Model(model, others) => model.offset(date, others).map(|o| o.bias)"
m=src/measurements/partials.rs
try NamedMeasurement $m "let shared: Found = from_fn(|i| if i < WITHOUT_SHIFT { own[i] } else {" "let shared: Found = from_fn(|i| if i < PARAMETERS { own[i] } else {"
# without this line only a station that never moves could get derivatives by a shift of the Earth, for which Orekit has no parameters
try NamedMeasurement $m "if own[i].is_none() { all.d[6 + i] = 0.0; }" "if own[i].is_some() { all.d[6 + i] = 0.0; }"
try NamedMeasurement $m "modelled.extend(observer.clock.variables());" ""
try NamedMeasurement $m "if !emitter_first { station(observer, 3, 16); }" "if emitter_first { station(observer, 3, 16); }"
try NamedMeasurement $m "Gradient::variable(unknowns.first + c.of(n).unwrap_or(c.spare), value)" "Gradient::variable(unknowns.first + c.spare, value)"
m=src/measurements/correction/links.rs
# where Orekit has a number that both clocks share changes only the last digit of a sum that ends iterations: nothing in 2 million cases
try NamedMeasurement $m "columns.by_number(12, [row" "columns.by_number(11, [row"
try NamedMeasurement $m "6 => found[AMBIGUITY]" "6 => None"
# orbit determination with them: which number a parameter is, from where it starts and from when it counts
unset CASES
CASES=60
m=src/estimation/numbers.rs
try NamedEstimation $m "all.filter(&mut list, true);" ""
try NamedEstimation $m "all.sort(&mut list);" ""
try NamedEstimation $m "all[id].name == parameter.name" "all[id].name <= parameter.name"
try NamedEstimation $m "all.set_reference_date(id, Some(last));" "all.set_reference_date(id, Some(last.shifted(1.0)));"
m=src/estimation.rs
try NamedEstimation $m "Quantity::Between(if let Link::OneWay(kind) = kind { Link::OneWay(kind.changed(now)) } else { kind }, clock.changed(3, now))" "Quantity::Between(if let Link::OneWay(kind) = kind { Link::OneWay(kind.changed(now)) } else { kind }, clock)"
try NamedEstimation $m "clock: sender.clock.changed(3, now)" "clock: sender.clock"
try NamedEstimation $m "Observation { quantity, clock: self.clock.changed(0, now)," "Observation { quantity, clock: self.clock,"
# a clock that is ahead by years moves a satellite so far that its orbit cannot be followed
CASES="120 63"
m=src/measurements.rs
try NamedEstimation $m "if dt.abs() <= 60.0 { Ok(()) }" "if dt.abs() <= 1e99 { Ok(()) }"
# ambiguities that are parameters, and how they are fixed at integers
unset CASES
CASES="6000 12"
m=src/gnss/ambiguity.rs
try NamedAmbiguity $m "place == self.ids.len()" "place + 1 >= self.ids.len()"
try NamedAmbiguity $m "all[id].selected && is_free(&all[id])" "is_free(&all[id])"
try NamedAmbiguity $m "all[id].selected && is_free(&all[id])" "all[id].selected"
try NamedAmbiguity $m "(near - least).abs().max((most - near).abs()) > 1e-15" "(near - least).abs().min((most - near).abs()) > 1e-15"
try NamedAmbiguity $m "(near - least).abs().max((most - near).abs()) > 1e-15" "(near - least).abs().max((most - near).abs()) > 0.5"
try NamedAmbiguity $m "(rint(d.value()), d.limits())" "(d.value(), d.limits())"
try NamedAmbiguity $m "covariance.get(first + places[i]).and_then(|row| row.get(first + places[j]))" "covariance.get(first + places[j]).and_then(|row| row.get(first + places[i]))"
try NamedAmbiguity $m "covariance.get(first + places[i]).and_then(|row| row.get(first + places[j]))" "covariance.get(first + i).and_then(|row| row.get(first + j))"
try NamedAmbiguity $m "if places.len() < ambiguities.len() { return Err(others()); }" "if places.len() < ambiguities.len() { return Ok(Vec::new()); }"
try NamedAmbiguity $m "covariance.len() != first + estimated.len()" "false"
try NamedAmbiguity $m "places.len() != estimated.len()" "false"
try NamedAmbiguity $m "all.set_most(estimated[place], integer as f64)?;" ""
try NamedAmbiguity $m "all.set_most(ambiguity, f64::INFINITY)" "all.set_most(ambiguity, 1e9)"
try NamedAmbiguity $m "const SCALE: f64 = 67_108_864.0;" "const SCALE: f64 = 1.0;"
unset CASES
m=src/control/aim.rs
CASES="60 alone"
try Aim $m "let most = most.abs(); " ""
try Aim $m "v.normalize().scale(most)" "v.scale(most / v.norm())"
try Aim $m "Ok(if forward { delta_v } else { -delta_v })" "Ok(delta_v)"
try Aim $m "let speed = newton(guess, |speed| Ok(mean.at_speed(speed, direction, site, &frames)? - wanted))?;
                Ok(limited(direction.scale(speed) - velocity, most))" "let speed = newton(guess, |speed| Ok(mean.at_speed(speed, direction, site, &frames)? - wanted))?;
                Ok(direction.scale(speed) - velocity)"
try Aim $m "Ok(unit(v)?.scale(speed - v.norm()))" "Ok(unit(v)?.scale(speed) - v)"
try Aim $m "unit(p.cross(v).cross(site.position))" "unit(p.cross(v)).map(|w| w.cross(site.position))"
try Aim $m "(for_axis(site, wanted)? + velocity).norm()" "velocity.norm()"
try Aim $m "const ACCURACY: f64 = 1.0e-6;" "const ACCURACY: f64 = 1.0e-4;"
try Aim $m "for _ in 0..MOST {" "for _ in 0..3 {"
try Aim $m "{ return Ok(next); }" "{ return Ok(x); }"
try Aim $m "above(semi_major_axis(now, mu).value(), theory.radius())?;
" ""
try Aim $m "there.velocity], tle::MU)" "there.velocity], mu)"
try Aim $m "r / (-r * v.norm_sq() / T::from(mu) + 2.0)" "r * mu / (-r * v.norm_sq() + 2.0 * mu)"
try Aim $m "own: if site.in_teme { teme } else { Tree::GCRF }" "own: Tree::GCRF"
try Aim src/analytical/partials/mod.rs "*x = *x + d * damping;" "*x = *x + d;"
CASES="100 free"
try Aim src/propagation/maneuvers.rs "mu: orbit.then_some(self.mu)" "mu: Some(3.986004415e14)"
CASES="60 numerical"
try Aim src/propagation/maneuvers.rs "let sign = if forward { 1.0 } else { -1.0 };" "let sign = 1.0;"
CASES="60 analytical TLE"
try Aim src/events/flying.rs "in_teme: view.own == Frame::Teme" "in_teme: false"
CASES="60 analytical KEPLER"
try Aim src/events/flying.rs "(aim.at(&site, forward)?, if forward { 1.0 } else { -1.0 })" "(aim.at(&site, forward)?, 1.0)"
CASES="100 alone"
m=src/dsst/osculating.rs
try Aim $m "let longitudes = [to(Anomaly::Mean)?, to(Anomaly::Eccentric)?, true_];" "let longitudes = [to(Anomaly::Mean)?, to(Anomaly::Eccentric)?, to(Anomaly::Mean)?];"
try Aim $m "self.central[0]), Vector3::PLUS_K.into());" "self.central[0]), Vector3::PLUS_I.into());"
m=src/control/aim.rs
try Aim $m "Self::Dsst(_) => 6378136.6," "Self::Dsst(_) => 6.9e6,"
try Aim $m "rows([1.0, 0.0, c2, c3, c4, c5, c6])" "rows([1.0, 0.0, c2, c3, c4, c5, 0.0])"
unset CASES
m=src/lambert.rs
CASES=4000
try Lambert $m "revolutions.filter(|_| !self.backward)" "revolutions"
try Lambert $m "Some(n) => n..=n," "Some(n) => 0..=n,"
try Lambert $m "[revolutions.into(), self.max_revolutions.into()]" "[revolutions.into(), (self.max_revolutions + 1).into()]"
try Lambert $m "Shape::Ellipse } else { Shape::Hyperbola }" "Shape::Hyperbola } else { Shape::Ellipse }"
try Lambert $m "2.0 / 3.0 * (1.0 - (sigma * sigma * sigma))" "2.0 / 3.0 * (1.0 + (sigma * sigma * sigma))"
try Lambert $m "Self::searching(search, mu, posigrade, [p2, p1], -dt)" "Self::searching(Search::default(), mu, posigrade, [p2, p1], -dt)"
try Lambert $m "Gradient::<8>::variable(4, dt) - Gradient::variable(0, 0.0)" "Gradient::<8>::variable(4, dt) + Gradient::variable(0, 0.0)"
try Lambert $m "const SINGULAR: f64 = 1.0e-11;" "const SINGULAR: f64 = 1.0e-3;"
unset CASES
m=src/control/corrector.rs
CASES="120 numerical"
try LambertCorrection $m "c.abs() <= self.tolerance" "c.abs() <= 1.0e-4"
try LambertCorrection $m "Lu::new(block, self.singular)" "Lu::new(block, 1.0e-16)"
try LambertCorrection $m "if outcome.t != end.since(start) { return Ok(None); }" ""
try LambertCorrection $m "return Ok(Corrected { velocities: None, iterations }) };" "return Ok(Corrected { velocities: None, iterations: iterations + 1 }) };"
try LambertCorrection $m "&self.matrix), &self.jacobian))" "&self.matrix), &IDENTITY))"
try LambertCorrection $m "return Ok(Some([self.correction.positions[0], velocity]));" "return Ok(variables.to_cartesian(&y, forces.mu).map(|y| motion(&y)));"
CASES="600 numerical"
try LambertCorrection $m "self.matrix = first;" "self.matrix = IDENTITY;"
CASES="120 numerical"
try LambertCorrection $m "velocity = Vector3::new(x, y, z) + velocity;" "velocity = velocity + Vector3::new(x, y, z).scale(1.0000000000000002);"
CASES="200 free"
try LambertCorrection $m "(outcome.t == end.since(start)).then_some(there)" "Some(there)"
CASES="60 analytical"
try LambertCorrection $m "end.orbit.position_alone()" "end.orbit.position"
try LambertCorrection $m "(end.date == target).then(" "true.then("
try LambertCorrection $m "let velocity = if way.without_elements() { velocity } else if let Theory::Navigation(..) = way.flight.theory() {" "let velocity = if false { velocity } else if false {"
try LambertCorrection $m "satellite.message.elements[0].is_nan()" "false"
try LambertCorrection $m "orbit, mass: self.correction.mass }" "orbit, mass: 1.0 }"
unset CASES
m=src/relative/escort.rs
CASES="200 numerical"
try Escort $m "let sign = if self.forward { 1.0 } else { -1.0 };" "let sign = 1.0;"
try Escort $m "c.start.date <= date } else" "c.start.date < date.shifted(-1.0) } else"
try Escort $m "self.later.iter().rev().find(begun)" "self.later.iter().find(begun)"
try Escort $m "[0.0; 6], mu);" "[0.0; 6], mu * 1.0000000000000002);"
CASES="150 KEPLER"
try Escort $m "c.start.date >= date }" "true }"
try Escort $m "Target::of(&state.orbit, state.date)?" "Target::of(&flown.end.orbit, state.date)?"
# one case whose target has left its first orbit, a hyperbola
CASES="2000 KEPLER"
try Escort src/relative/mod.rs "1.0 + self.open * cos(anomaly) <= 0.0" "false"
CASES="200 numerical"
try Escort src/propagation/maneuvers.rs "if let Aim::Chaser { .. } = impulse.aim { return Ok(*y); }" ""
try Escort src/propagation/ode.rs "changes.push((*event, ye));" "changes.push((*event, step.y1));"
CASES="150 BROUWER_LYDDANE"
try Escort src/events/flying.rs "Self::Restart | Self::Impulse { aim: Aim::Chaser { .. }, .. } => Ok(*old)," "Self::Restart => Ok(*old),"
unset CASES
m=src/control/aim/field.rs
try FieldAim $m "Self::Fixed(delta_v) => Ok(if forward { delta_v } else { -delta_v })," "Self::Fixed(delta_v) => Ok(delta_v),"
try FieldAim $m "let most = most.abs();" ""
try FieldAim $m "((energy + orbit.mu / position.norm()) * 2.0).sqrt()" "(energy + orbit.mu / position.norm()).sqrt() * std::f64::consts::SQRT_2"
try FieldAim $m "limited(unit(velocity)?.scale(speed - velocity.norm()), most)" "limited(unit(velocity)?.scale(speed) - velocity, most)"
try FieldAim $m "place.momentum().cross(position)" "position.cross(place.momentum())"
try FieldAim $m "rotation.apply_inverse(delta_v)" "rotation.apply(delta_v)"
try FieldAim $m "let sign = if forward { one } else { -one };" "let sign = one;"
try FieldAim $m "Ok((new.near(orbit, orbit.variables)?, mass))" "Ok((new, mass))"
try FieldAim $m "larger(x.abs(), larger(y.abs(), z.abs()))" "larger(larger(x.abs(), y.abs()), z)"

unset CASES
# names and values of their own for the parameters of all forces, joined where the names are the same
CASES="300 motions"
try AllParameters src/ffi/forces.rs "self.more(ctx)?.by_name()" "self.more(ctx)?"
try AllParameters src/forces/mod.rs "Self { named: true, ..self }" "self"
try AllParameters src/propagation/mod.rs "(work.turning || more.named)" "work.turning"
m=src/propagation/named.rs
try AllParameters $m '{} attraction coefficient' '{} attraction coefficients'
try AllParameters $m "Driver::of(name, gm, ATTRACTION, Driver::POSITIVE)" "Driver::of(name, gm, ATTRACTION, Driver::FREE)"
try AllParameters $m "Driver::of(name, 1.0, COEFFICIENT, Driver::POSITIVE).with(value)" "Driver::of(name, value, COEFFICIENT, Driver::POSITIVE)"
try AllParameters $m "Driver::of(name, reference, COEFFICIENT, Driver::FREE).with(value)" "Driver::of(name, reference, COEFFICIENT, Driver::POSITIVE).with(value)"
try AllParameters $m "central(field.mu).with(own.gravity.unwrap_or(field.mu))" "central(own.gravity.unwrap_or(field.mu))"
try AllParameters $m "Slot::Gravity => self.central.gravity = Some(value)" "Slot::Gravity => self.central.gravity = None"
try AllParameters $m "Slot::SolidTides => self.central.solid_tides = Some(value)" "Slot::SolidTides => self.central.solid_tides = None"
try AllParameters $m "Slot::OceanTides => self.central.ocean_tides = Some(value)" "Slot::OceanTides => self.central.ocean_tides = None"
try AllParameters $m "Slot::Body(i) => self.bodies[i].1 = value," "Slot::Body(i) => self.bodies[i].1 = value + value * 1e-15,"
try AllParameters $m "light.factor = value;" "light.factor = 1.0;"
try AllParameters $m "drag.factor = value;" "drag.factor = 1.0;"
try AllParameters $m "a.driver.referring(before.driver.reference)" "a.driver"
try AllParameters $m '"_MEDIAN", "_DURATION"' '"_DURATION", "_MEDIAN"'
try AllParameters $m "(now.first_duration(), Driver::POSITIVE)" "(0.0, Driver::POSITIVE)"
try AllParameters $m "(0.0, Driver::FREE) };" "(0.0, Driver::POSITIVE) };"
try AllParameters $m "before.flow(), FLOW, FLOWS_OUT" "before.flow(), FLOW, Driver::FREE"
try AllParameters $m "before.thrust(), THRUST, Driver::POSITIVE" "burn.thrust(), THRUST, Driver::POSITIVE"
try AllParameters $m "m.burns[i].with_flow(value)" "m.burns[i].with_flow(value.min(-1e-4))"
try AllParameters $m "m.burns[i].shared[0] = Some(first.parameter)" "m.burns[i].shared[0] = None"
try AllParameters $m "m.burns[i].shared[1] = Some(first.parameter)" "m.burns[i].shared[1] = None"
try AllParameters $m "more.forces[i].share(k, first.parameter)" "more.forces[i].share(k + 1, first.parameter)"
try AllParameters $m "matches!(slot, Slot::Burning(_, Limit::Duration))" "false"
try AllParameters $m "now != dates" "now[0] != dates[0]"
m=src/parameters/shared.rs
try AllParameters $m "self.joined = Some((all, list));" "drop((all, list));"
try AllParameters $m "columns.sort_by(|a, b| by_name(&a.driver.name, &b.driver.name));" ""
try AllParameters $m "driver.selected = self.is_selected(&driver.name);" "driver.selected |= self.is_selected(&driver.name);"
m=src/parameters/joined.rs
try AllParameters $m "(*burn, driver.selected) else" "(*burn, false) else"
m=src/events/driven.rs
try AllParameters $m "Start => [(Median, 0.5 * delta), (Duration, -delta)]" "Start => [(Median, 0.5 * delta), (Duration, delta)]"
try AllParameters $m "Stop => [(Median, 0.5 * delta), (Duration, delta)]" "Stop => [(Median, 0.5 * delta), (Duration, -delta)]"
m=src/forces/light.rs
try AllParameters $m "one('B', self.b.1.len()).chain(one('D', self.d.1.len()))" "one('D', self.b.1.len()).chain(one('B', self.d.1.len()))"
try AllParameters $m '.chain(waves("cos")).chain(waves("sin"))' '.chain(waves("sin")).chain(waves("cos"))'
m=src/forces/partials/mod.rs
try AllParameters $m "a.driver.selected = true;" ""
try AllParameters $m "from(reference, dial(numbered(&shared, k)" "from(0.0, dial(numbered(&shared, k)"
try AllParameters $m "1.0 / (1 << 22) as f64" "1.0 / (1 << 21) as f64"
try AllParameters $m 'called("thrust declination")' 'called("thrust delta")'
try AllParameters $m "[-FRAC_PI_2, FRAC_PI_2]" "[-2.0 * FRAC_PI_2, 2.0 * FRAC_PI_2]"
try AllParameters $m "FLOW: f64 = 1.0 / 4096.0" "FLOW: f64 = 1.0 / 2048.0"
try AllParameters $m "FLOWS_OUT: [f64; 2] = [f64::NEG_INFINITY, 0.0]" "FLOWS_OUT: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY]"
try AllParameters $m "|| self.shared.iter().any(|s| s.1 == p)" ""
m=src/ffi/forces.rs
try AllParameters $m "forces.central.relativity.get_or_insert(forces.mu);" ""
try AllParameters $m ".map_or(ephemeris.gm(b), |g| g.1)" ".map_or(ephemeris.gm(b), |_| ephemeris.gm(b))"
m=src/propagation/mod.rs
try AllParameters $m "self.central.gravity.unwrap_or(gravity.mu)" "gravity.mu"
try AllParameters $m "self.central.relativity.unwrap_or(self.mu)" "self.mu"
try AllParameters $m "tides.solid.map(|_| self.central.solid_tides)" "tides.solid.map(|_| self.central.ocean_tides)"
m=src/propagation/partials/forces.rs
try AllParameters $m "Gradient::variable(6, drag.coefficient) * drag.factor" "Gradient::variable(6, drag.coefficient)"
try AllParameters $m "Gradient::variable(0, drag.factor) * drag.coefficient" "Gradient::variable(0, drag.factor) * drag.factor"
try AllParameters $m "(1.0 / mass * light.factor * light.area)" "(1.0 / mass * light.area * light.factor)"
try AllParameters $m "Gradient::<1>::variable(0, light.factor) * (1.0 / mass) * light.area * light.reflection" "Gradient::<1>::variable(0, light.factor) * (1.0 / mass) * light.reflection * light.area"
try AllParameters $m "self.flow[k] += 1.0;" "self.flow[k] -= 1.0;"
m=src/propagation/partials/mod.rs
try AllParameters $m "if timed(parameters) {
        if watching.is_some() { return Err(Failure::NoDerivatives); }
        let first = Beginning::of_cartesian(variables" "if false {
        if watching.is_some() { return Err(Failure::NoDerivatives); }
        let first = Beginning::of_cartesian(variables"
m=src/propagation/partials/whole.rs
try AllParameters $m "matrix: first.as_flattened().to_vec(), columns: vec![0.0; 6 * count]" "matrix: first.as_flattened().to_vec(), columns: vec![1e-9; 6 * count]"
CASES="300 orbits"
# only orbit determination asks for the mass here
m=src/propagation/partials/mod.rs
try AllParameters $m "(flows || forces.more" "(false || forces.more"
m=src/propagation/named.rs
try AllParameters $m "central(base.mu).with(self.mu)); }
        if let Some((field, _)) = base.gravity" "central(own.gravity.unwrap_or(base.mu)).with(self.mu)); }
        if let Some((field, _)) = base.gravity"
try AllParameters $m "central(before).with(gm)" "central(before).with(self.mu)"
m=src/parameters/shared.rs
try AllParameters $m ".and_then(|(_, a)| all.find(list, &a.driver.name));" ".and_then(|(_, a)| all.find(list, &a.driver.name)).filter(|_| !matches!(parameter, Parameter::Attraction(_)));"
m=src/estimation/timings.rs
try AllParameters $m "b.driven.select(limit, true);" ""
try AllParameters $m "named.join();" ""
m=src/estimation.rs
try AllParameters $m "known.or_else(|| timings::guess(self.forces, burner, limit))" "timings::guess(self.forces, burner, limit)"

unset CASES
# the same for the forces on mean elements
CASES=60
m=src/dsst/named.rs
try MeanParameters $m '{} attraction coefficient' '{} attraction coefficients'
try MeanParameters $m "Driver::of(name, reference, ATTRACTION, Driver::POSITIVE).with(gm)" "Driver::of(name, reference, ATTRACTION, Driver::FREE).with(gm)"
try MeanParameters $m "Driver::of(name, 1.0, COEFFICIENT, Driver::POSITIVE).with(value)" "Driver::of(name, value, COEFFICIENT, Driver::POSITIVE)"
try MeanParameters $m "Driver::of(name, reference, COEFFICIENT, Driver::FREE).with(value)" "Driver::of(name, reference, COEFFICIENT, Driver::POSITIVE).with(value)"
try MeanParameters $m "central(field.mu, self.zonal)" "central(self.zonal, self.zonal)"
try MeanParameters $m "central(field.mu, self.tesseral)" "central(base.mu, self.tesseral)"
try MeanParameters $m "central(base.by_body(i), mu)" "central(base.mu, mu)"
try MeanParameters $m "central(made_with(given.sunlight), *mu)" "central(base.mu, *mu)"
try MeanParameters $m "central(made_with(given.drag), *mu)" "central(base.mu, *mu)"
try MeanParameters $m "central(made_with(given.newtonian), self.newtonian.unwrap_or(self.mu))" "central(base.mu, self.newtonian.unwrap_or(self.mu))"
try MeanParameters $m "Slot::Zonal => self.zonal = value" "Slot::Zonal => self.zonal = value * (1.0 + 1e-15)"
try MeanParameters $m "Slot::Tesseral => self.tesseral = value" "Slot::Tesseral => self.tesseral = value * (1.0 + 1e-15)"
try MeanParameters $m "Slot::Body(i) => self.bodies[i].1 = value" "Slot::Body(i) => self.bodies[i].1 = value * (1.0 + 1e-15)"
try MeanParameters $m "Slot::ByBody(i) => self.by_bodies[i] = value" "Slot::ByBody(i) => self.by_bodies[i] = value * (1.0 + 1e-15)"
try MeanParameters $m "light.factor = value;" "light.factor = 1.0;"
try MeanParameters $m "light.reflection = value;" "light.reflection = value.max(0.5);"
try MeanParameters $m "drag.factor = value;" "drag.factor = 1.0;"
try MeanParameters $m "drag.coefficient = value;" "drag.coefficient = value.max(1.0);"
try MeanParameters $m "Slot::Newtonian => self.newtonian = Some(value)" "Slot::Newtonian => self.newtonian = None"
m=src/dsst.rs
try MeanParameters $m "central: [own.zonal, own.tesseral]" "central: [own.tesseral, own.zonal]"
try MeanParameters $m "self.central.bodies.map_or(self.mu, |all| all[i])" "self.mu"
try MeanParameters $m "mu: own.sunlight.unwrap_or(forces.mu)" "mu: forces.mu"
try MeanParameters $m "mu: own.drag.unwrap_or(forces.mu)" "mu: forces.mu"
try MeanParameters $m "let (own, mu) = (forces.given(), forces.central.newtonian.unwrap_or(forces.mu));" "let (own, mu) = (forces.given(), forces.mu);"
# each force only in the columns of its own parameters
try MeanParameters $m "if of.has(p) { s[i] += d; }" "s[i] += d;"
try MeanParameters $m "Parameter::Attraction(of)) => b == of" "Parameter::Attraction(_)) => b == b"
try MeanParameters $m "| Parameter::LightFactor) |" ") |"
m=src/dsst/osculating.rs
try MeanParameters $m "self.surface.iter().map(Surface::source)" "self.surface.iter().map(|_| Source::Light)"
try MeanParameters $m "parameter(Parameter::Attraction(*b), *gm, parameters), central(*mu)" "parameter(Parameter::Attraction(*b), *gm, parameters), central(by_zonal)"
CASES="30 all 4x4 with own values with parameters"
m=src/dsst/named.rs
try MeanBatch $m "central(base.mu, self.mu)" "central(self.zonal, self.mu)"
try MeanBatch $m "Slot::Orbit => self.mu = value" "Slot::Orbit => {}"
# where a force has no value, there are no derivatives at all
CASES="60 all 4x4 with own values"
m=src/dsst.rs
try MeanPartials $m "if numbers.iter().any(|x| x.v.is_nan()) { *self = Self::nothing(parameters.len(), f64::NAN); }" ""
# filters start with the values that the builder makes from normalized ones
CASES="40 all 4x4 with own values"
m=src/estimation/mean.rs
try MeanEstimation $m "named.set(&d.name, g.at(g.start));" "let _ = (&d.name, g);"
# what a filter tells is rounded once more than what it goes on with; one value of a hundred thousand shows it
CASES="300 orbits seed=7"
m=src/estimation/filter.rs
try AllParameters $m "state[c] = again(state[c], i);" "let _ = (c, i);"

unset CASES
# forces of one name have the same limits; these have others
m=src/parameters/joined.rs
try Parameters $m "if id != common { self.place(common, self.all[id].driver.value); }" "if id != common { self.place(common, value); }"

# almanacs of GLONASS in all scales, and both models in any frames
unset CASES
CASES=20
m=src/analytical/glonass.rs
try AlmanacFrames $m "Ok(Self::from_node(date, seconds, orbit, scale, utc))" "Ok(Self::from_node(date, seconds, orbit, Scale::Glonass(utc), utc))"
try AlmanacFrames $m "start: moscow_day(date, utc).0" "start: day"
try AlmanacFrames $m "!(0..=86400).contains(&time.seconds)" "!(0..86400).contains(&time.seconds)"
try AlmanacFrames $m "attos: time.attos };" "attos: 0 };"
try AlmanacFrames $m "Self { satellite, ..self }" "{ _ = satellite; self }"
try AlmanacFrames $m "(date.since(scale.to_epoch(&first)) / 86400.0) as i32 + 1" "(date.since(scale.to_epoch(&first)) / 86400.0).round() as i32 + 1"
try AlmanacFrames $m "date.year - 1996) / 4 + 1" "date.year - 1997) / 4 + 1"
m=src/propagator/formula.rs
try AlmanacFrames $m "if !world.tree.is_inertial(frame) { return Err(world.tree.turning(frame)); }" ""
try AlmanacFrames $m "transform::<FullTransform>(self.ground, frame, date)" "transform::<FullTransform>(world.ground, frame, date)"
# what is kept for the frame of the Earth, taken for any other one too
try AlmanacFrames $m "if self.ground == world.ground { site.from_ground(date) }" "if true { site.from_ground(date) }"
try AlmanacFrames src/propagator/state.rs "let [p, v, _] = tree.state(self.frame, frame, self.date, [self.position(), self.velocity(), Vector3::ZERO]);" "let (p, v) = tree.position_velocity(self.frame, frame, self.date, self.position(), self.velocity());"
try AlmanacFrames $m "?), self.mass))" "?), 1000.0))"
# the way over GCRF differs only in last digits
try AlmanacFrames src/propagator/common.rs "world.tree.center(ephemeris, body.into(), frame, self.date)" "world.tree.state(Tree::GCRF, frame, self.date, ephemeris.motion(body, Moment::new(self.date)))"
try AlmanacFrames src/frames/tree/bodies.rs "Place::Body(axes(center.parent()))" "Place::Body(BodyFrame::GCRF)"
# Intelsat's elements with derivatives
CASES=60
m=src/analytical/intelsat/field.rs
try IntelsatField $m "t.times(rate).to_radians()" "t.to_radians().times(rate)"
try IntelsatField $m "date.since(&self.epoch).part()" "date.since(&FieldEpoch::from(self.epoch.date)).part()"
try IntelsatField $m "((rate - m1) * 3.0)" "(rate * 3.0)"
try IntelsatField $m ".times(size) * 1000.0" ".times(size * 1000.0)"
try IntelsatField $m "c2.times(lat_c * lat_s)" "c2.times(lat_c).times(lat_s)"
try IntelsatField $m "[x.v, x.d, x.dd].map(T::whole)" "[x.v, x.d, x.d].map(T::whole)"
try IntelsatField $m "*date, T::ZERO + MU)" "*date, T::ZERO + MU * (1.0 + f64::EPSILON))"
try IntelsatField $m "acceleration: part(|x| x.dd)" "acceleration: part(|x| x.d)"
# poles by any formula
m=src/bodies/formula.rs
try FormulaPoles $m "node.norm_sq().value() >= f64::MIN_POSITIVE" "node.norm_sq().value() > 0.0"
try FormulaPoles $m "|| node.norm_sq().value().is_nan()" ""
try FormulaPoles $m "- now) / 10.0;" "- now) * 0.1;"
try FormulaPoles $m "Triple([rate * 0.0, rate * 0.0, rate * 1.0])" "Triple([T::ZERO, T::ZERO, rate])"
try FormulaPoles $m "Ok(FieldTurn::uniform(self.equator(date)?, whole(turn.rate)))" "Ok(FieldTurn::uniform(self.equator(date)?, -whole(turn.rate)))"
try FormulaPoles $m "acceleration: whole(turn.acceleration)" "acceleration: whole(turn.rate)"
try FormulaPoles $m "        self.formulas.retain(|(c, _)| *c != center);" ""
try FormulaPoles $m "map_or([Self::constant(f64::NAN); 4]" "map_or([Self::constant(0.5); 4]"
try FormulaPoles $m "dd: q.dd" "dd: q.d"
try FormulaPoles $m "turns.vectors::<f64>(&date.into())" "turns.vectors::<f64>(&date.shifted(1e-6).into())"
try FormulaPoles src/bodies.rs "        self.formulas.retain(|(c, _)| *c != center);" ""
try FormulaPoles src/bodies/poles.rs "if let Some(turns) = self.formula_of(center) { return turns.meridian(&at.date.into()); }" ""
try FormulaPoles src/bodies/poles.rs "if let Some(turns) = self.formula_of(center) { return T::equator(turns, at.date); }" ""
unset CASES
# covariances in frames of trees, at other dates, along propagators and trajectories, and between dates
CASES="600 trees"
m=src/covariance/frames.rs
try Covariance $m "(At(a, variables), _) if !inertial(a) && variables != Cartesian => return Err(no_elements(variables))," ""
try Covariance $m "(At(a, _), At(b, _)) if a == b => (*covariance, from)," ""
try Covariance $m "let variables = if inertial(b) { variables } else { Cartesian };" ""
try Covariance $m "tree.state(home, frame, seen, [orbit.position, orbit.velocity, orbit.acceleration()?])" "[orbit.position, orbit.velocity, orbit.acceleration()?]"
try Covariance $m "if inertial(a) { (states(covariance, variables, Cartesian)?, a) } else" "if a == home { (states(covariance, variables, Cartesian)?, a) } else"
try Covariance $m "let at = if inertial(b) { b } else { home };" "let at = home;"
try Covariance $m "(Local(a), Local(b)) if a == b => (*covariance, to)," ""
try Covariance $m "into(a, home)?.inverse().then(&into(b, home)?)" "into(b, home)?.inverse().then(&into(a, home)?)"
try Covariance $m "std::ptr::addr_eq(*a, *b)" "true"
try Covariance $m "std::ptr::addr_eq(*a, *b)" "false"
try Covariance $m "if from == variables { return Ok(*covariance); }" ""
try Covariance $m "if turns && from != Variables::Cartesian { return Err(no_elements(from)); }" ""
try Covariance $m "if turns && from != Variables::Cartesian { return Err(no_elements(from)); }
    if from == variables { return Ok(*covariance); }
    if turns { return Err(Orekit::CannotChangeCovarianceTypeIfDefinedInNonInertialFrame.into()); }
    if matches!(about, Reference::Local(_)) { return Err(Orekit::CannotChangeCovarianceTypeIfDefinedInLof.into()); }" "if turns { return Err(Orekit::CannotChangeCovarianceTypeIfDefinedInLof.into()); }"
try Covariance $m "if turns && from != Variables::Cartesian { return Err(no_elements(from)); }
    if from == variables { return Ok(*covariance); }
    if turns { return Err(Orekit::CannotChangeCovarianceTypeIfDefinedInNonInertialFrame.into()); }
    if matches!(about, Reference::Local(_)) { return Err(Orekit::CannotChangeCovarianceTypeIfDefinedInLof.into()); }" "if let Reference::Local(_) = about { return Err(Orekit::CannotChangeCovarianceTypeIfDefinedInLof.into()); }"
try Covariance $m "encounter_transform(self.plane, self.other, [p, v])" "encounter_transform(self.plane, [p, v], self.other)"
try Covariance $m "Self::Center => -p, Self::Backward => -v" "Self::Center => p, Self::Backward => v"
try Covariance $m "tree.transform(self.inertial, self.ground, date)" "tree.transform(self.ground, self.inertial, date)"
try Covariance $m "= about && tree.is_inertial(frame) {" "= about && frame == home {"
try Covariance $m "date.shifted(dt), &later, home, there, about" "date.shifted(dt), orbit, home, there, about"
try Covariance $m "date.shifted(dt), &later, home, there, about" "date, &later, home, there, about"
try Covariance $m "Orbit::new(variables, values, orbit.mu).map_err(open)?.transition(dt)" "{ let _ = (values, open); same.transition(dt) }"
try Covariance $m "if let Some(kind) = variables.angle() { values[5] = same.angle_alone(kind)?; }" ""
m=src/covariance/propagated.rs
try Covariance $m "first: change_type(tree, &there, orbit, now, variables)?" "first: there"
try Covariance $m "let now = Reference::Frame(self.frame, self.variables);" "let now = Reference::Frame(self.frame, Variables::Cartesian);"
try Covariance $m "Reference::Local(_) => Variables::Cartesian };" "Reference::Local(_) => Variables::Keplerian(crate::orbits::Anomaly::Mean) };"
try Covariance $m "let Reference::Local(_) = self.about else { return Ok((there, now)) };" ""
unset CASES
# local orbital frames that turn, with the acceleration of each model
m=src/covariance/along.rs
try Covariance $m "acceleration: if turns { acceleration().ok()? } else { Vector3::ZERO }" "acceleration: Vector3::ZERO"
try Covariance $m "acceleration: if turns { model.motion(t.since(date)).acceleration } else { Vector3::ZERO }" "acceleration: Vector3::ZERO"
try Covariance $m "if turns { satellite.whole_motion_at(date, &frame.from_earth_full(earth, date))[2] } else { Vector3::ZERO }" "Vector3::ZERO"
try Covariance $m "[self.about, self.to].iter()" "[self.about].iter()"
try Covariance src/gnss/partials.rs "|down| up.then(&StaticTransform { translation: Vector3::ZERO, rotation: down.rotation }.into())" "|_| up"
CASES="1000 trees"
m=src/covariance/interpolation.rs
try Interpolation $m "change_type(tree, &c, &orbits[i], now, EQUINOCTIAL_ELEMENTS)" "Some(c)"
try Interpolation $m "Reference::Frame(orbits_in, EQUINOCTIAL_ELEMENTS))?" "Reference::Frame(frame, EQUINOCTIAL_ELEMENTS))?"
try Interpolation $m "if frame == orbits_in { Ok(orbit) } else { tree.orbit(&orbit, frame, orbits_in, date) }" "Ok(orbit)"
try Interpolation $m "if frame == orbits_in { Ok(orbit) } else {" "if false { Ok(orbit) } else {"
try Interpolation $m "if !tree.is_inertial(at) { return Ok((here, found, now)); }" ""
try Interpolation $m "&here, orbits_in, Reference::Frame(orbits_in, variables), to)?" "&here, orbits_in, Reference::Frame(orbits_in, Variables::Cartesian), to)?"
try Interpolation $m "equinoctial(first + i)" "equinoctial(i)"
try Interpolation $m "same_attraction(orbits)?;" ""
m=src/covariance/mapper.rs
try Interpolation $m "if let Local(axes) = about { axes } else { BETWEEN.into() }" "BETWEEN.into()"
try Interpolation $m "At(to.frame, with_kind(to.orbit.variables)?)" "At(to.frame, from.orbit.variables)"
try Interpolation $m "(tree, &moved, &ahead, At(" "(tree, &moved, to.orbit, At("
try Interpolation $m "&local, to.date, to.orbit, to.frame, Local(axes), there" "&local, to.date, &ahead, to.frame, Local(axes), there"
try Interpolation $m "change_type(tree, &found, &ahead, there, variables)?" "change_type(tree, &found, to.orbit, there, variables)?"
try Interpolation $m "let first = change_type(tree, &first, from.orbit, now, from.orbit.variables)?;" "let first = change_type(tree, &first, to.orbit, now, from.orbit.variables)?;"
# only for the next orbit in a frame that moves fast
CASES="3000 trees"
try Interpolation $m "(from.date.shifted(dt), &ahead)" "(to.date, &ahead)"
CASES="1000 trees"
m=src/orbits/orbit.rs
try Interpolation $m "if self.forced { return self.forced_transition(y, kind, dt); }" "if self.forced { return None; }"
try Interpolation $m "self.rates.map(Real::constant)" "[Real::constant(0.0); 6]"
try Interpolation $m "        rows[5] = later.angle(kind)?;
" ""
unset CASES
unset CASES
# fits of orbit models to states, with parameters of forces, impulses and burns
m=src/conversion.rs
CASES="90 DERIVATIVES"
try ForceFit $m "elements[i].first }), others)" "elements[i].at(1.0) }), others)"
try ForceFit $m ".chain(parameters.found().iter().map(Driver::normalized))" ".chain(parameters.found().iter().map(|_| 0.0))"
try ForceFit $m "end <= self.start || places.iter().any(|p| p.date > end)" "end <= self.start"
try ForceFit $m "return Err(Error::new(Orekit::OrbitTypeNotAllowed, [self.orbit.variables.name().into(), Variables::Cartesian.name().into()]))" "return Err(Error::NoOrbit).into(), Variables::Cartesian.name().into()]))"
try ForceFit $m "*to = matrix[i][j] * elements[j].scale;" "*to = matrix[i][j];"
try ForceFit $m "*to = x * a.driver.scale;" "*to = x;"
# Orekit builds the model of the best numbers once more, and a date of a burn moves with every trial
try ForceFit $m "let (values, others) = self.split(&elements, &point);
        parameters.set_normalized(others);" "let (values, _) = self.split(&elements, &point);"
m=src/conversion/parameters.rs
try ForceFit $m 'return Err(Error::new(Orekit::InconsistentSelection, ["START", "STOP", "MEDIAN", "DURATION"].map(|end| format!("{burn}_{end}").into())));' 'return Err(Error::NoSuchName(Orekit::InconsistentSelection, ["START", "STOP", "MEDIAN", "DURATION"].map(|end| format!("{burn}_{end}").into())));'
m=src/propagation/partials/mod.rs
CASES="600 DERIVATIVES 93"
try ForceFit $m "fn shows_end(&self, wanted: usize) -> bool { self.shown.get(wanted) == Some(&true) }" "fn shows_end(&self, _: usize) -> bool { false }"
# the first search goes backward if the first place is before the start and there are few
CASES="600 DERIVATIVES 315"
try ForceFit $m "fn overdue(&self) -> bool { self.overdue }" "fn overdue(&self) -> bool { false }"
# places and measurements later than an impulse by less than what the seconds can show
CASES="600 DERIVATIVES 381"
try ForceFit $m "if onward { date <= there }" "if onward { date <= there || true }"
m=src/propagation/partials/whole.rs
CASES="600 DERIVATIVES 154"
try ForceFit $m "if fits { plan.shown" "if false { plan.shown"
CASES="600 DERIVATIVES 508"
try ForceFit $m "Plan { overdue: fits," "Plan { overdue: false,"
# orbit determination with measurements exactly where there is an impulse, or later than one by less than what the seconds can show
CASES="24 0 16 edges"
m=src/propagation/partials/mod.rs
try BurnEstimation $m "variation.shown = shown(start, wanted, &seconds, forward);" ""
CASES="24 0 18 edges"
try BurnEstimation $m "if onward { date <= there } else { date >= there }" "if onward { date <= there } else { true }"
# impulses between the start and the first measurement, which Orekit leaves out
CASES="40 0 38 edges"
try BurnEstimation $m "Course::<N>::new(&calm, parameters, start, state, steps)" "Course::<N>::new(forces, parameters, start, state, steps)"
CASES="40 0 25 edges"
m=src/propagation/partials/whole.rs
try BurnEstimation $m "if k + 1 < ends.len() { &calm } else { forces }" "forces"
# a fit with nothing that is free
CASES="240 FORMULAS 17"
try ForceFit src/conversion.rs "if start.is_empty() { model(start, places)?; return Err(nothing_to_find()); }" "if start.is_empty() { model(start, places)?; return Err(Hipparchus::ZeroNorm.into()); }"
# an engine pushes along the nadir of the satellite where a shadow ends
CASES="40 0 10 edges seed=2"
try BurnEstimation src/propagation/partials/mod.rs "motion.work.turning = true;" ""
# a place before the start that is mostly rounding and lies right above a pole
CASES="240 DERIVATIVES 179 seed=3"
try ForceFit src/attitude.rs "axes.is_defined_with_rate(p, v)" "axes.is_defined(p, v)"
# a place before the start where there is no mass left
CASES="600 DERIVATIVES 346"
m=src/conversion.rs
try ForceFit $m "if state[6] <= 0.0 { possible = Err(Error::new(Orekit::NotPositiveSpacecraftMass, [state[6].into()])); }
                else if " "if "
# a place that the first step puts into the centre of the Earth, where the satellite cannot be turned
CASES="100 DERIVATIVES 2"
m=src/conversion.rs
try ForceFit $m "|more| !more.scene.attitude.is_defined(p, v)" "|_| false"
CASES="60 DIFFERENCES"
try ForceFit $m "(_, Parameters::Forces(named)) => named.forces().mu" "(_, Parameters::Forces(_)) => self.orbit.mu"
CASES="40 MEAN_ELEMENTS"
try ForceFit $m "(_, Parameters::Mean(named, _)) => named.forces().mu" "(_, Parameters::Mean(..)) => self.orbit.mu"
try ForceFit $m "*kept = averaged;" "*kept = averaged.filter(|_| false);"
try ForceFit $m "for a in named.joined() { averaged.set(a.parameter, a.driver.value()); }" "for a in named.joined().iter().skip(1) { averaged.set(a.parameter, a.driver.value()); }"
m=src/dsst/osculating.rs
try ForceFit $m "Some(Self(Equinoctial::new(orbit.values, kind)))" "Some(Self(Equinoctial::new(orbit.values, if kind == Anomaly::True { kind } else { Anomaly::Mean })))"
CASES="150 FORMULAS"
m=src/conversion.rs
try ForceFit $m "filter(|d| d.selected).map_or" "filter(|_| true).map_or"
try ForceFit $m "=> Path::Kepler(mu)" "=> Path::Kepler(self.orbit.mu)"
try ForceFit $m "=> Path::BrouwerLyddane(field, m2.ok_or_else(other_model)?)" "=> Path::BrouwerLyddane(field, 0.0)"
try ForceFit $m "fly(&mut flight, scene" "fly(&mut flight.clone(), scene"
m=src/conversion/parameters.rs
try ForceFit $m 'return Err(Error::new(Orekit::UnsupportedParameterName, [name.into(), known.join(", ").into()]));' "return Err(Error::new(0));"
try ForceFit $m "Driver::of(CENTRAL_ATTRACTION, mu, ATTRACTION, Driver::POSITIVE)" "Driver::of(CENTRAL_ATTRACTION, mu, 2.0 * ATTRACTION, Driver::POSITIVE)"
# states in other frames, and those that another propagator is asked for
CASES="200 FORMULAS"
m=src/conversion.rs
try FrameFit $m "Self { position, velocity, ..self }" "Self { position, velocity: if velocity.x.is_nan() { velocity } else { self.velocity }, ..self }"
try FrameFit $m "t < span" "t <= span"
try FrameFit $m "std::iter::successors(Some(0.0), |t| Some(t + step))" "(0u32..).map(|i| f64::from(i) * step)"
# one search makes its steps shorter until their squares vanish
CASES="240 MEAN_ELEMENTS" JAVA_OPTS="-Xmx2g -Dcase=97"
try FrameFit src/math/levenberg_marquardt.rs "parameter = max(low, parameter + correction);" "parameter = f64::max(low, parameter + correction);"
unset JAVA_OPTS
CASES="60 DERIVATIVES"
m=src/propagation/partials/whole.rs
try FrameFit $m " && !(fits && in_any_frame(forces, parameters))" ""

unset CASES
# engines that detectors start and stop: what these measure with derivatives, and the matrices there
CASES="200 engines"
m=src/events/varied.rs
try ForcePartials $m "let time = if forward { time } else { -time };" ""
try ForcePartials $m "acceleration: Triple::fixed(a) }" "acceleration: Triple::fixed(a.scale(0.999)) }"
try ForcePartials $m "Ok(cirf?.then(&tirf?.then(&itrf?)))" "Ok(cirf?.then(&tirf?).then(&itrf?))"
try ForcePartials $m "a.v < b.v || a.v.is_nan() && !(b.v < a.v)" "a.v > b.v"
try ForcePartials $m "if b.v < a.v || a.v.is_nan() { a }" "if b.v > a.v { a }"
try ForcePartials $m "Some(path.position()?.dot(path.motion()?[1]))" "Some(path.position()?.dot(path.motion()?[1]) * 2.0)"
try ForcePartials $m "Some(least(date.since_epoch(*start), -date.since_epoch(*end)))" "Some(constant(least(date.since_epoch(*start), -date.since_epoch(*end)).v))"
try ForcePartials $m "path.seen_in(&world.fields(), [from, to])?.0[2])" "path.seen_in(&world.fields(), [from, from])?.0[2])"
try ForcePartials $m ".dot_fixed(normal.normalize())" ".dot_fixed(*normal)"
try ForcePartials $m "point.latitude - *limit" "constant(point.latitude.v) - *limit"
try ForcePartials $m "point.altitude - *limit" "constant(point.altitude.v) - *limit"
try ForcePartials $m "scene.ellipsoid.field_geodetic(p).latitude.d }" "p.delta().d }"
try ForcePartials $m "{ p.alpha().d }" "{ constant(p.alpha().d.v) }"
try ForcePartials $m "Some(through(elevation, air) - *minimum)" "Some(through(elevation, air) * 1.0001 - *minimum)"
try ForcePartials $m "elevation + a.at(elevation.v)" "elevation * (1.0 + a.at(elevation.v) / elevation.v)"
try ForcePartials $m "- mask.elevation(sight.azimuth.v)" "- mask.elevation(-sight.azimuth.v)"
try ForcePartials $m "first(p, v)).ok()?.delta().d)" "first(p, v)).ok()?.alpha().d)"
try ForcePartials $m "Some(-through(elevation, air) + *dusk)" "Some(through(elevation, air) - *dusk)"
try ForcePartials $m "separation - hidden + size" "separation - hidden + size.v"
try ForcePartials $m "separation - hidden - size" "separation - hidden - size.v"
try ForcePartials $m "Some((first(p, v) - observer).angle_to(beacon - observer).ok()?.d)" "Some((first(p, v) - observer).angle_to(beacon).ok()?.d)"
# filters around detectors have their own memory for these
try ForcePartials $m "if let Sieve::Enabled(_, asked) = sieve { *asked = false; }" ""
try ForcePartials $m "Self::Opposite => -g," "Self::Opposite => constant((-g).v),"
try ForcePartials $m "Self::Positive => most(constant(f64::MIN_POSITIVE), most(-g, g))," "Self::Positive => constant((most(constant(f64::MIN_POSITIVE), most(-g, g))).v),"
try ForcePartials $m "Self::Negative => least(constant(-f64::MIN_POSITIVE), least(-g, g))," "Self::Negative => constant((least(constant(-f64::MIN_POSITIVE), least(-g, g))).v),"
try ForcePartials $m "let enabled = self.parts[1].value(s) > 0.0;" "let enabled = self.parts[1].value(s) < 0.0;"
try ForcePartials $m "Measure::Not(_) => -self.parts[0].unfiltered(s, path)" "Measure::Not(_) => self.parts[0].unfiltered(s, path)"
m=src/propagation/partials/mod.rs
try ForcePartials $m "const SAME: f64 = 1.0e-11;" "const SAME: f64 = 1.0e-16;"
try ForcePartials $m "([x, y, z, u, v, w], if forward" "([x, y, z, 0.0 * u, 0.0 * v, 0.0 * w], if forward"
try ForcePartials $m "if forward { time } else { -time })" "time)"
try ForcePartials $m "!self.is_orbitless() { (self.underivable, self.left_range) = (true, true); }" "!self.is_orbitless() { }"
m=src/forces/engine.rs
try ForcePartials $m "!self.detectors[k].measure.of_dates()" "true"
# those are refused in orbit determination and by their own number
CASES=200
m=src/ffi/estimation.rs
try ForceEstimation $m "if e == Failure::NoDerivatives.into() { -8 } else { -1 }" "-1"
# the shadow of a Moon that is no ball
CASES=
m=src/forces/partials/light.rs
try ForcePartials $m "let date = FieldEpoch { date: s.date, shift: Gradient::variable(3, 0.0) };" "let date = FieldEpoch { date: s.date, shift: Gradient::constant(0.0) };"
try ForcePartials $m "turned.position(FieldTriple(Triple::moving(s.p, AXES, s.v).0))" "FieldTriple(Triple::moving(s.p, AXES, s.v).0)"
# the same without a central body, and shadows of balls and cylinders along axes that turn
CASES="1600 0 behind-the-Moon"
try FreePartials $m "Place::Moon => TURNING_MOON, Place::Earth" "Place::Moon => return None, Place::Earth"
CASES="1600 0 sunlight-with-a-cone,sunlight-with-a-cylinder"
m=src/propagation/free/seen.rs
try FreePartials $m "of(|x| x.d[0], p.0)" "of(|x| 0.0 * x.d[0], p.0)"
m=src/forces/partials/light.rs
try FreePartials $m "Some(Gradient { v: self.round_edge(k, p, Triple::from(seen.body(Body::Sun, s.date)))?.v, ..edge })" "{ let _ = seen; Some(edge) }"
# a central attraction without an orbit, where Orekit has no derivatives at such edges
CASES="1600 0 engine-by-events,engine-between-events"
m=src/propagation/partials/mod.rs
one 391 FreePartials $m "if asks { self.leaves(Orekit::UndefinedOrbit.into()); }" ""
# this shows only in few cases
CASES="333 engines"
try ForcePartials $m "{ w.stand(k); }" "{ let _ = (w, k); }"
# events of one crossing that are found in the wrong order, and a fit that ends where the ephemeris has no data
CASES="200 seed=11"
try Force src/propagation/maneuvers.rs "Some(c) if c.0 == date => c.1 = on, _ => self.changes.insert(i, (date, on))" "Some(c) if c.0 == date => c.1 = on, _ => { let _ = i; self.changes.push((date, on)) }"
CASES="1600 0 shooting seed=12"
try FreePartials src/propagation/free.rs "_ => seen.lost(law, date).then(|| seen.fault(date)),
        }" "_ => false seen.fault(date)),
        }"

# attitudes in any frame
unset CASES
CASES=400
try AttitudeFrames src/attitude/framed.rs 'laws.sort_by_key(|l| l.0);' ''
try AttitudeFrames src/attitude/framed.rs 'Self::Turning(_, start, _) => start.shifted(date.since(*start)),' ''
try AttitudeFrames src/attitude/framed.rs 'Self::Along(frame) => sky.change::<FullTransform>(to, *frame, date)?.turn,' 'Self::Along(frame) => sky.change::<FullTransform>(*frame, to, date)?.turn,'
try AttitudeFrames src/attitude/framed.rs 'to, start.shifted(elapsed))?' 'to, date)?'
try AttitudeFrames src/attitude/framed.rs "                if axis.norm() == 0.0 { return Err(Hipparchus::ZeroNormForRotationAxis.into()); }
                spinning(base" "                spinning(base"
try AttitudeFrames src/attitude/framed.rs "                if axis.norm() == 0.0 { return Err(Hipparchus::ZeroNormForRotationAxis.into()); }
                next(base" "                next(base"
try AttitudeFrames src/attitude/framed.rs 'motion.after(sky.change::<FullTransform>(to, *frame, date)?.turn) }' 'sky.turned(motion, *frame, to, date)? }'
try AttitudeFrames src/attitude/framed.rs 'Relative::ToLocal(inertial, axes) => offset.after(sky.local(*axes, satellite, *inertial, date, to)?)' 'Relative::ToLocal(inertial, axes) => sky.turned(offset.after(sky.local(*axes, satellite, *inertial, date, *inertial)?), *inertial, to, date)?'
try AttitudeFrames src/attitude/framed.rs '&|date| sky.mark_place(sun, date, *inertial))?;' '&|date| Some(sky.mark(sun, date, *inertial)?.position))?;'
try AttitudeFrames src/attitude/framed.rs 'Self::Frozen(base) => Motion::still(base.rotation(sky, satellite, date, to)?),' 'Self::Frozen(base) => Motion::still(base.motion(sky, satellite, date, to)?.rotation),'
try AttitudeFrames src/attitude/framed.rs 'next(motion.shifted(date.since(*start)).rotation, sky.axes(*frame, to, date)?)' 'next(sky.axes(to, *frame, date)?, motion.shifted(date.since(*start)).rotation)'
try AttitudeFrames src/attitude/framed.rs "Self::Joined(laws) => return joined(laws, date).ok_or(Orekit::NotEnoughAttitudeProviders)?.rotation(sky, satellite, date, to)," "Self::Joined(laws) => return Ok(joined(laws, date).ok_or(Orekit::NotEnoughAttitudeProviders)?.motion(sky, satellite, date, to)?.rotation),"
try AttitudeFrames src/attitude/framed.rs 'let first = laws.first()?.0;' 'let first = date;'
try AttitudeFrames src/attitude/framed.rs "Ok(rotation.compose(sky.axes(to, own, date)?, Convention::VectorOperator))" "Ok(rotation.compose(sky.axes(own, to, date)?.revert(), Convention::VectorOperator))"
try AttitudeFrames src/attitude/framed/ground.rs 'still(tree, self.inertial())?;' ''
try AttitudeFrames src/attitude/framed/ground.rs "match self { Self::Steered { phasing, .. } if Vector3::PLUS_K.cross(*phasing) == Vector3::ZERO => Err(Hipparchus::CannotNormalizeAZeroNormVector.into()), _ => Ok(()) }" "Ok(())"
try AttitudeFrames src/attitude/framed/ground.rs 'let to_body = if i == 1 {' 'let to_body = if i == 0 {'
try AttitudeFrames src/attitude/framed/ground.rs 'if s.acceleration == Vector3::ZERO { return' 'if false { return'
try AttitudeFrames src/attitude/framed/ground.rs 'let sliding = if to == self.body() { target } else {' 'let sliding = if to != self.body() { target } else {'
try AttitudeFrames src/attitude/framed/ground.rs 'sky.turned(facing(s, self.target(sky, satellite, date, *inertial)?)?, *inertial, to, date)' 'facing(sky.state(satellite, date, to)?, self.target(sky, satellite, date, to)?)'
try AttitudeFrames src/attitude/framed/ground.rs 'sky.mark(sun, date, to)?' 'sky.mark(sun, date, self.inertial())?'
try AttitudeFrames src/attitude/framed/looks.rs "if look.from_ground() || !direction[0].v.is_nan() {" "if !direction[0].v.is_nan() {"
try AttitudeFrames src/attitude/framed/looks.rs 'change.static_inverse().vector(' 'change.vector('
try AttitudeFrames src/attitude/framed/looks.rs 'sky.turned(motion, self.inertial, to, date)' 'Some(motion)'
try AttitudeFrames src/attitude/framed/ground.rs '.compose(from.revert(), Convention::VectorOperator).apply(Vector3::PLUS_I).alpha())' '.compose(from.revert(), Convention::FrameTransform).apply(Vector3::PLUS_I).alpha())'
try AttitudeFrames src/attitude/framed/switching.rs 'let there = match slew.seen { Some(motion) => motion, None =>' 'let there = match slew.seen.filter(|_| false) { Some(motion) => motion, None =>'
try AttitudeFrames src/attitude/framed/switching.rs "if past == future { return Ok(self.change(event.date, past, future)); }" ""
try AttitudeFrames src/attitude/framed/switching.rs "let window = range[1].since(range[0]);
        if window < event.threshold { return Err(Error::new(Orekit::TooShortTransitionTimeForAttitudesSwitch, [window.into(), event.threshold.into()])); }" ""
try AttitudeFrames src/attitude/framed/switching.rs 'if date > s.range[1] => s.laws[1],' 'if date >= s.range[1] => s.laws[1],'
try AttitudeFrames src/attitude/framed/switching.rs 'match self.phase(date) { Phase::Law(k) => self.laws[*k].rotation(sky, satellite, date, to), Phase::Slew(_) =>' 'match self.law(date) { Ok(law) => law.rotation(sky, satellite, date, to), Err(_) =>'
try AttitudeFrames src/attitude/framed/switching.rs '(d1, sky.turned(a1, slew.frame, to, d1)?)' '(d1, sky.turned(a1, slew.frame, to, d0)?)'
try AttitudeFrames src/attitude/framed/switching.rs 'if self.forward { self.line.after(date, phase, false); } else { self.line.before(date, phase, false); }' 'self.line.after(date, phase, false);'
try AttitudeFrames src/gnss/attitude.rs 'let (sun, momentum) = ((self.sun)(date)?, p.cross(v));' 'let (sun, momentum) = ((self.sun)(self.date)?, p.cross(v));'
try AttitudeFrames src/attitude/moving.rs 'if sizes.iter().any(|s| s.is_nan()) {' 'if false {'
# turns of navigation satellites without a length, whose dates are not numbers
CASES=1000
try GnssAttitude src/gnss/attitude.rs "else if motion.is_ok() { self.turns.insert(turn); }" "else if motion.is_ok() && turn.last().is_finite() { self.turns.insert(turn); }"
try GnssAttitude src/gnss/attitude.rs 'match turn.last().chronological().cmp(&self.nodes[i].turn.last().chronological())' 'match turn.last().cmp(&self.nodes[i].turn.last())'
try GnssAttitude src/gnss/attitude.rs 'match date.chronological().cmp(&self.nodes[i].turn.last().chronological())' 'match date.cmp(&self.nodes[i].turn.last())'
# laws that are refused are rare, and so are satellites at the centre of the Earth and samples of samples that have rounded dates
CASES=1200
try AttitudeFrames src/ellipsoid/field.rs 'if p.latitude.value() > FRAC_PI_2 {' 'if !(p.latitude.value() <= FRAC_PI_2) {'
try AttitudeFrames src/attitude/framed/looks.rs "if self.inertial == self.ground { return Ok::<_, Error>(seen(place).0); }" ""
try AttitudeFrames src/attitude/framed/looks.rs 'look.from_ground() && self.inertial != self.ground' 'look.from_ground()'
try AttitudeFrames src/frames/interpolated.rs '(t.shifted(dt), f.shifted(dt))' '(date, f.shifted(dt))'
try AttitudeFrames src/attitude/framed.rs 'Self::Spinning { base, .. } | Self::Frozen(base) | Self::Modified(base) => base.check(tree),' 'Self::Spinning { base, .. } | Self::Frozen(base) => base.check(tree),'
try AttitudeFrames src/attitude/framed.rs 'Self::Aligned(law) => still(tree, law.inertial),' ''
# two parallel axes of the satellite and a direction that is not a number
CASES="1200 seed=12"
try AttitudeFrames src/attitude/framed/looks.rs 'self.axes[0].cross(self.axes[1]) != Vector3::ZERO && ' ''
CASES="20 nested"
try FieldFrame src/frames/interpolated/field.rs '(t.shifted(dt.value()), boxed(' '(date.date, boxed('
# the sign of a zero, and a Sun in line with a satellite
CASES="1200 seed=14"
try AttitudeFrames src/attitude/framed/ground.rs 'Rotation::aligning([sight, sight.cross(velocity).normalize()], [Vector3::PLUS_K, Vector3::PLUS_J])' 'crate::attitude::pointing(target, p, velocity)'
CASES="1200 seed=15"
try AttitudeFrames src/gnss/attitude.rs "if aside == Vector3::ZERO { lost.get_or_init(crate::attitude::no_axes); }" ""
# propagations with such attitudes: the numbers are those of cases, the series, and the kind, which is 3 for one law that may remember, 4 for laws and frames that remember, 5 for impulses at events, 6 without a
# central body and 7 for analytical propagation
CASES="1000 0 0"
try AttitudeFlights src/propagation/ode.rs 'problem.begins(next.t, &next.y, &next.slope, true);' ''
# laws that compute their own date put a transition just after its event
CASES="2000 0 0"
try AttitudeFlights src/attitude/guidance.rs "Phase::Turn(_) => Ok(self.motion(date, course, world)?.rotation)," "Phase::Turn(_) => if let Ok(law) = self.law(date) { law.rotation(date, &mut self.here(world, date, From::Course(course, date), None)) } else { Ok(self.motion(date, course, world)?.rotation) },"
CASES="500 0 3"
try AttitudeFlights src/propagation/mod.rs "Some(Some(Ok(q))) => self.met = q," "Some(Some(Ok(_))) => {}"
try AttitudeFlights src/propagation/mod.rs 'let turned = turned.as_ref().unwrap_or(&s);' 'let turned = &s;'
CASES="1000 0 4"
try AttitudeFlights src/propagation/mod.rs 'match self.attitude(date, y, Some(&slope)) { Some(a) => self.met = a.rotation, None => self.left_range = true }' ''
try AttitudeFlights src/propagation/mod.rs 'Some(a) => self.met = a.rotation, None' 'Some(_) => {} None'
try AttitudeFlights src/propagation/mod.rs 'if !self.work.engines.get(force).and_then(Option::as_ref).is_some_and(|f| f.on(date)) { continue; }' ''
try AttitudeFlights src/propagation/mod.rs 'if self.forces.maneuvers.is_some_and(|m| m.is_found(event)) { return true; }' ''
try AttitudeFlights src/propagation/mod.rs '(found..events + usize::from(listens))' '(0..events + usize::from(listens))'
try AttitudeFlights src/propagation/mod.rs '(found..events + usize::from(listens))' '(found..events)'
try AttitudeFlights src/propagation/mod.rs 'if self.remembers() && !self.turn_any(' 'if false && !self.turn_any('
try AttitudeFlights src/propagation/mod.rs 'if self.remembers() && !o.slope[0].is_nan()' 'if false'
try AttitudeFlights src/propagation/mod.rs '(more.burns() || self.remembers())' 'more.burns()'
try AttitudeFlights src/propagation/mod.rs '{ self.left_range |= self.tell(Some(index), self.start.shifted(t), y, &slope()).is_none(); }' '{ self.tell(Some(index), self.start.shifted(t), y, &slope()); }'
try AttitudeFlights src/propagation/ode.rs 'problem.begins(0.0, y0, &first, false);' ''
try AttitudeFlights src/propagation/ode.rs 'self.problem.tells() && if self.step.h' 'self.problem.tells() && false && if self.step.h'
try AttitudeFlights src/attitude/guidance.rs ' || plan.all().any(Law::remembers)' ''
CASES="2000 1 4"
try AttitudeFlights src/attitude/guidance.rs 'sky.as_ref().is_some_and(|s| s.0.tree.remembers()) || ' ''
# without this the port makes samples for a date that is not a number until its memory is full
try AttitudeFlights src/frames/interpolated.rs '        // there are no samples up to such a date
        if !date.is_finite() { return FullTransform::UNDEFINED; }' ''
CASES="600 0 6"
try AttitudeFlights src/propagation/free.rs "if let Ok(o) = &outcome && motion.tell_end(end, o).is_none() { return Err(motion.why()); }" ""
try AttitudeFlights src/propagation/mod.rs 'acceleration: slope.map_or(Vector3::ZERO,' 'acceleration: slope.map_or(Vector3::PLUS_I,'
try AttitudeFlights src/attitude/guidance.rs 'Self::Straight(s) => Box::new(Mover { frame, path: move |date: Epoch| s.after(date.since(start)).parts() }),' 'Self::Straight(s) => Box::new(Mover { frame, path: move |_: Epoch| s.parts() }),'
CASES="1000 0 7"
try AttitudeFlights src/events/flying.rs "Detector { response: Response::Restart, ..corners(&dates).map_err(|why| Halt { date: start, why })? }" "corners(&dates).map_err(|why| Halt { date: start, why })?"
try AttitudeFlights src/events/flying.rs '&on_orbit(f.frame, old.orbit, old.date), old.date, f.frame' '&on_orbit(f.frame, old.orbit.shifted(1e-3)?, old.date), old.date, f.frame'
CASES="2000 0 7"
try AttitudeFlights src/events/flying.rs 'dates.dedup();' ''
try AttitudeFlights src/events/flying.rs 'for date in [self.flight.below, date] { self.turned(date)?; }' ''
try AttitudeFlights src/events/flying.rs 'for date in [self.flight.below, date] {' 'for date in [date] {'
try AttitudeFlights src/events/flying.rs '            self.flight.below = date;
' ''
try AttitudeFlights src/events/flying.rs 'let end = course.at(end);' 'let end = (end, course.turns.len().wrapping_sub(1));'
try AttitudeFlights src/events/flying.rs 'let end = self.at(to);
            for at in [&from, &end]' 'let end = self.at(to); self.at(to);
            for at in [&from, &end]'
try AttitudeFlights src/events/flying.rs 'if self.remembers && let Some(r) = &mut self.recent[k] { r.turned = self.turns.get(turn).copied(); }' 'if self.remembers && let Some(r) = &mut self.recent[k] { r.turned = self.turns.last().copied().filter(|_| turn > 0); }'
try AttitudeFlights src/events/flying.rs '.any(Framed::remembers))' '.any(|_| false))'
try AttitudeFlights src/events/flying.rs "if law.is_some() && course.flight.has_effects() && !course.remembers { course.turned(course.flight.below).map_err(|why| Halt { date: from, why })?; }" ""
try AttitudeFlights src/analytical/flight.rs 'below: self.start, effects' 'below: self.initial_date(), effects'
# an impulse with an attitude of its own for a flight with laws one after the other, and frames that remember with laws that do not
CASES="2000 1 7"
try AttitudeFlights src/events/flying.rs 'f.sky.tree.remembers() || std::iter::once' 'std::iter::once'
try AttitudeFlights src/events/flying.rs '(i + 1, l.clone())' '(*i, l.clone())'
# one flight of 20000 in which the position alone differs from that of the motion in a digit that a law without rates shows
CASES="20000 1 7" JAVA_OPTS="-Xmx2g -Dcase=241"
try AttitudeFlights src/events/flying.rs 'fn moves_whole(&self) -> bool { !matches!(self.flight.theory(), Theory::Joined(_)) }' 'fn moves_whole(&self) -> bool { true }'
unset JAVA_OPTS
unset CASES
# builders: orbits from numbers and back
CASES=3000
m=src/builders/orbit.rs
try OrbitFactory $m "            d.set(d.reference);
        }
        Ok" "        }
        Ok"
try OrbitFactory $m "let turned = if frame == self.frame { *orbit } else" "let turned = if frame == frame { *orbit } else"
try OrbitFactory $m "            d.reference = x;
" ""
try OrbitFactory $m "            d.set(x);
" ""
try OrbitFactory $m "(self.date, self.mu) = (date, orbit.mu);" "self.date = date;"
try OrbitFactory $m "(self.date, self.mu) = (date, orbit.mu);" "self.mu = orbit.mu;"
try OrbitFactory $m "(d.reference, d.reference_date) = (d.value(), None);" "d.reference_date = None;"
try OrbitFactory $m "values[5] = orbit.angle_alone(kind)?;" "_ = kind;"
try OrbitFactory $m '["αM", "αE", "αv"]' '["αM", "αv", "αE"]'
try OrbitFactory $m '["λM", "λE", "λv"]' '["λM", "λE", "αv"]'
try OrbitFactory $m '"hx", "hy", of' '"hy", "hx", of'
try OrbitFactory $m "(_, 0) => Driver::POSITIVE," "(_, 0) => Driver::FREE,"
try OrbitFactory $m "(Variables::Keplerian(_), 1) => [0.0, 1.0]," ""
try OrbitFactory $m "(Variables::Keplerian(_), 2) | (Variables::Circular(_), 3) =>" "(Variables::Keplerian(_), 2) =>"
try OrbitFactory $m "(Variables::Circular(_) | Variables::Equinoctial(_), 1 | 2) => [-1.0, 1.0]," ""
try OrbitFactory $m "self.variables = self.variables.with_angle(angle);" "_ = angle;"
try OrbitFactory src/builders/orbit.rs "for d in drivers { check_scale(&d.name, d.scale)?; }" "_ = check_scale;"
# builders: integrators from settings
CASES="builders 2000"
m=src/builders/integrator.rs
try Integrator $m "const MASS: f64 = 1.0e-6;" "const MASS: f64 = 1.0e-7;"
try Integrator $m "(position, position / p.norm())" "(position, position / v.norm())"
try Integrator $m "(velocity, mass, fast, min(near, fast))" "(velocity, mass, fast, near)"
try Integrator $m "self.of_motion(orbit.position_alone(), orbit.velocity)" "self.of_motion(orbit.position, orbit.velocity)"
try Integrator $m "orbit.mu * dp / (orbit.velocity.norm() * orbit.position.norm_sq())" "orbit.mu * dp / orbit.position.norm_sq() / orbit.velocity.norm()"
try Integrator $m "            angle = variables.with_angle(Anomaly::True);
" ""
try Integrator $m "if carried[..6].iter().any(|x| x.is_nan()) { return Err(Error::new(Orekit::SingularJacobianForOrbitType, [variables.name().into()])); }" ""
try Integrator $m "relative[..6].iter().fold(relative[6], |a, &b| min(a, b))" "relative[0]"
try Integrator $m "map_or(absolute[6], |row|" "map_or(absolute[0], |row|"
try Integrator $m "variables.with_angle(Anomaly::Mean)))" "variables))"
try Integrator $m "matches!(self, Self::Even(..)) && !tree.is_inertial(frame)" "!tree.is_inertial(frame)"
try Integrator $m "matches!(self, Self::Even(..)) && !tree.is_inertial(frame)" "false"
try Integrator $m "min: min.abs()," "min: if *min < 0.0 { 2.0 * min.abs() } else { *min },"
try Integrator $m "max: max.abs()," "max: if *max < 0.0 { 2.0 * max.abs() } else { *max },"
# the integrators themselves
CASES="calls 100"
m=src/propagation/ode/methods.rs
try Integrator $m "(2.0 - r) / 6.0, (2.0 + r) / 6.0" "(2.0 - r) / 6.0, (2.0 + r) / 6.0000001"
try Integrator $m "(-637.0 - 357.0 * q) / 90.0" "(-637.0 - 357.0 * q) / 90.0000001"
try Integrator $m "-1.0 / 20.0 + x * (-1.0 / 20.0 + x * (1.0 / 4.0" "-1.0 / 20.0 + x * (-1.0 / 20.0 + x * (1.0 / 5.0"
try Integrator $m "(6, -1.0 / 40.0)" "(6, -1.0 / 41.0)"
try Integrator $m "h = steps.filter(run.step.h * growth(error, 5.0), end > 0.0, false)?;" "h = steps.filter(run.step.h * growth(error, 4.0), end > 0.0, false)?;"
try Integrator $m "h = steps.after(run.step.h * growth(error, 5.0), run.step.t0, end)?;" "h = run.step.h * growth(error, 5.0);"
try Integrator $m "Ok(if past(t + h) { end - t } else { h })" "Ok(if past(t + 1.5 * h) { end - t } else { h })"
try Integrator $m "if h > self.max { self.max } else if" "if"
try Integrator $m "if shape == Shape::DormandPrince54 { run.step.k[6] } else" "if shape == Shape::DormandPrince54 { run.step.k[5] } else"
# whether the first steps ask at every point is seen by a test only: a force would have to refuse just these points
try Integrator $m "found.push((t, y, k[0]));" "found.push((t, y, k[1]));"
try Integrator $m "let first = theta <= 0.5;" "let first = theta < 0.4;"
try Integrator $m "(Shape::Midpoint, false) => weights([left * theta, -left * (1.0 + theta)])," "(Shape::Midpoint, false) => weights([left * theta, -left * (1.0 + 1.0000001 * theta)]),"
try Integrator $m "third * (5.0 - 6.0 * theta), third," "third * (5.0 - 6.0 * theta), third * theta,"
try Integrator $m "let f2 = if first { f1 * (1.0 - theta) } else { left * theta };" "let f2 = f1 * (1.0 - theta);"
try Integrator $m "h * (-1.0 / 12.0 + theta * (1.0 +" "h * (-1.0 / 12.0 + theta * (1.0000000001 +"
try Integrator $m "theta * 5.0 / 8.0 * (2.0 * theta - 1.0)" "theta * 5.0 / 8.0 * (3.0 * theta - 1.0)"
# a change of the state right at the end
CASES="steps 300" try Integrator $m "done: stop || !restarted && reached" "done: stop || reached"
m=src/propagation/ode/bulirsch_stoer.rs
try Integrator $m "> 4.0 * max(1.0e-15" "> 0.01 * max(1.0e-15"
try Integrator $m "if j <= 1 && k < 2" "if false"
try Integrator $m "if target > 1 && self.cost[target - 1] < 0.8 * self.cost[target]" "if target > 1 && self.cost[target - 1] < 0.9 * self.cost[target]"
# after a rejected step there are never more series than in that step, whatever is best
try Integrator $m "if k == 1 { return if rejected { 1 } else { 2 }; }" "if k == 1 { return 1; }"
CASES="calls 100 1" try Integrator $m "if self.cost[k] < 0.9 * self.cost[best] { k.min(LAST) } else { best }" "best"
# no orbit was found whose errors grow so much from one series to the next that the 4 matters
try Integrator $m "largest = max(4.0 * error, 1.0);" "largest = 1.0e-3 * error;"
try Integrator $m "max(bound / 4.0, min(1.0 / bound, 0.94" "max(bound / 4.0, min(1.0 / bound, 0.93"
try Integrator $m "log10(max(1.0e-10, steps.relative[0]))" "log10(max(1.0e-10, 100.0 * steps.relative[0]))"
CASES="calls 140 1" try Integrator $m "(PARTS[0] * PARTS[0]) as f64" "PARTS[0] as f64"
try Integrator $m "} else if (first || last) && good" "} else if last && good"
try Integrator $m "} else if (first || last) && good" "} else if first && good"
try Integrator $m "if error > 10.0 { again" "if error > 1.0e10 { again"
try Integrator $m "let length = min(next, longest);" "let length = next;"
try Integrator $m "for j in 1..=k - half {" "for j in 1..=(k - half).min(3) {"
try Integrator $m "for f in &mut slopes[l.div_ceil(2)..=k]" "for f in &mut slopes[l.div_ceil(2)..k]"
try Integrator $m "if mu > 2 { p[7][i] = 16.0 * (dots[3][i] - 6.0 * (b - a) + 3.0 * p[5][i]); }" "if mu > 2 { p[7][i] = 16.0 * (dots[3][i] - 6.0 * (b - a) + 4.0 * p[5][i]); }"
try Integrator $m "+ f1 * p[j + 2][i] - f2 * p[j][i]);" "+ (f1 * p[j + 2][i] - f2 * p[j][i]));"
CASES="steps 60" try Integrator $m "+ (t4 * c_dot + t4_dot * c) / h;" "+ (t4 * c_dot + t4_dot * c / h);"
m=src/propagation/ode/adams.rs
try Integrator $m ".wrapping_pow(j as u32).wrapping_mul(j + 1)" ".wrapping_pow(j as u32).wrapping_mul(j + 2)"
try Integrator $m "        run.problem.start_again(run.step.t0, &{ run.step.y0 });
" ""
try Integrator $m "starting(run, n.div_ceil(2) + 1, steps)?" "starting(run, n / 2 + 1, steps)?"
try Integrator $m "if corrected { n + 1 } else { n } as f64;" "n as f64;"
try Integrator $m "if k % 2 == 0 { sum[i] - row[i] } else { sum[i] + row[i] }" "if k % 2 == 1 { sum[i] - row[i] } else { sum[i] + row[i] }"
try Integrator $m "(signed - scaled[i])) / steps.tolerance(i, predicted[i].abs())" "(signed - scaled[i])) / steps.tolerance(i, max(before[i].abs(), predicted[i].abs()))"
try Integrator $m "            transformer.correct(&memory.scaled, &scaled, &mut memory.high);
" ""
try Integrator $m "slope[j] += d * order as f64;" "slope[j] += d;"
# a sum that overflows appears from ten steps on
CASES="builders 3000"
try Integrator $m ".wrapping_pow(j as u32)" ".saturating_pow(j as u32)"
CASES="calls 100"
m=src/propagator/mean.rs
try Integrator src/propagator/integrated.rs "        common.mass_rates = D::NUMERICAL;" ""
try Integrator $m ".steady().with(landed)" ".with(landed)"
unset CASES
# derivatives that are not finite come up once in 60,000 orbits
m=src/math/matrix.rs
CASES="60000 seed=7"
try OrbitFactory $m "if diagonal.contains(&0.0) { return None; }" "if !diagonal.iter().all(|d| d.abs() > 0.0) { return None; }"
unset CASES
# builders: propagators from normalized numbers
m=src/builders/propagating.rs
CASES="600 0 KEPLER,STORED,TLE"
try PropagatorBuilder $m "for d in new.six_mut() { d.selected = true; }" ""
CASES="400 0 all"
try PropagatorBuilder $m "None => self.set_numbers(&self.numbers())?" "None => {}"
try PropagatorBuilder $m "names.iter().zip(numbers).try_for_each" "names.iter().rev().zip(numbers).try_for_each"
CASES="600 0 KEPLER,STORED,TLE"
try PropagatorBuilder $m "return Err(Error::new(Hipparchus::DimensionsMismatch, [numbers.len().into(), names.len().into()]));" ""
try PropagatorBuilder $m "if let Some(id) = self.centre { self.set_mu(self.all[id].value()); }" ""
try PropagatorBuilder $m "{ f.drivers = renewed(&f.drivers)?; }" "{ _ = f; }"
CASES="6000 0 STORED"
try PropagatorBuilder $m "if !matches!(self.recipe, Recipe::Stored { .. }) { f.drivers" "{ f.drivers"
CASES="600 0 KEPLER,STORED,TLE"
try PropagatorBuilder $m "if self.impulses.is_empty() { Box::new(flight) }" "if self.impulses.len() < 2 { Box::new(flight) }"
try PropagatorBuilder $m "(new.law, new.mass, new.scene) = (law, self.mass, self.scene);" "(new.law, new.scene) = (law, self.scene);"
try PropagatorBuilder $m "(new.law, new.mass, new.scene) = (law, self.mass, self.scene);" "(new.mass, new.scene) = (self.mass, self.scene);"
try PropagatorBuilder $m "let first = Box::new(factory.clone());
        let mut new" "let first = Box::new({ let mut f = factory.clone(); f.date = f.date.shifted(1.0); f });
        let mut new"
try PropagatorBuilder $m "                new.deselect();
                new
            }" "                new
            }"
try PropagatorBuilder $m "        new.deselect();
        if let Some(law)" "        if let Some(law)"
try PropagatorBuilder $m "law: given.as_ref().map(|_| law.clone())" "law: given.clone()"
try PropagatorBuilder $m "if let Recipe::Stored { table, law, .. } = &self.recipe { return" "if let (Recipe::Stored { table, law, .. }, None) = (&self.recipe, numbers) { return"
try PropagatorBuilder $m "if let Some(drag) = self.parameter(&f.drag.name) { f.drag = drag.clone(); }" ""
try PropagatorBuilder $m "&& f.drag.name == name { f.drag.set(value); }" "&& f.drag.name == name && value > 0.0 { f.drag.set(value); }"
try PropagatorBuilder $m "&f.orbit()?, law, mass)?, sure)?)" "&f.orbit()?, law, mass)?, false)?)"
try PropagatorBuilder $m "        if value(self) != before { self.told(name); }
" ""
CASES="600 0 BROUWER_LYDDANE,ECKSTEIN_HECHLER"
try PropagatorBuilder $m "        new.set_mu(field.mu);
        Ok(new)" "        Ok(new)"
try PropagatorBuilder $m "        new.set_mu(field.mu);
        new.add(vec![Driver::of(\"M2\"" "        new.add(vec![Driver::of(\"M2\""
try PropagatorBuilder $m "for d in self.others() { new.select(&d.name, d.selected)?; }" ""
try PropagatorBuilder $m "        new.add(vec![Driver::of(\"M2\", m2, 1.0 / (1_u64 << 32) as f64, Driver::FREE).with(m2)])?;" "        new.add(vec![Driver::of(\"M2\", m2, 1.0 / (1_u64 << 32) as f64, Driver::POSITIVE).with(m2)])?;"
m=src/propagator/impelled.rs
CASES="600 0 KEPLER,BROUWER_LYDDANE,ECKSTEIN_HECHLER,TLE EVENTS"
try PropagatorBuilder $m "(detector.checked_sub(self.own.len()), &mut self.others)" "(Some(detector), &mut self.others)"
try PropagatorBuilder $m "detector: event.detector - self.own.len(), ..*event" "detector: (event.detector - self.own.len()).saturating_sub(1), ..*event"
try PropagatorBuilder $m "Ok(w.effect.map_or(Answer::Stop, Answer::Change))" "Ok(Answer::Continue)"
try PropagatorBuilder $m "w.detector.response.to(event.increasing) == Action::Continue" "w.detector.response.to(!event.increasing) == Action::Continue"
m=src/builders/tle.rs
CASES="600 0 TLE"
try PropagatorBuilder $m "            d.reference = x;
            d.set(x);" "            d.set(x);"
try PropagatorBuilder $m "element_number: t.element_number + 1, revolution: t.revolution.wrapping_add(turns)" "element_number: t.element_number, revolution: t.revolution"
try PropagatorBuilder $m "(self.date, self.mu) = (date, orbit.mu);" "self.date = date;"
try PropagatorBuilder $m "Driver::of(&self.drag.name, self.drag.value(), self.drag.scale" "Driver::of(&self.drag.name, self.drag.reference, self.drag.scale"
try PropagatorBuilder $m 'of("TleEccentricity", t.e, [0.0, 1.0])' 'of("TleEccentricity", t.e, [0.0, 0.9])'
m=src/builders/propagating.rs
CASES="600 0 NAVIGATION"
CASES="400 0 NAVIGATION" try PropagatorBuilder src/gnss/orbit.rs "if e * e == 1.0 { f64::NAN } else { 1.0 }" "1.0"
try PropagatorBuilder $m "d.reference = f.references()[k]; d.set(f.values()[k]);" "d.set(f.values()[k]);"
# limits of a parameter that are changed before a new orbit or date
CASES="1000 0 NAVIGATION" try PropagatorBuilder $m "f.set_date_within(date, |seconds| { self.all.set(id, seconds); self.all[id].value() });" "f.set_date(date);"
CASES="1000 0 NAVIGATION" try PropagatorBuilder $m "d.set(f.values()[k]); f.set(k, d.value());" "d.set(f.values()[k]);"
try PropagatorBuilder $m "position(|k| k.name == name) { f.set(k, value); }" "position(|k| k.name == name) && k != TIME { f.set(k, value); }"
try PropagatorBuilder $m "let last = FullTransform { turn: Motion::still(last.rotation), ..FullTransform::IDENTITY };" "let last = FullTransform { turn: Motion::still(crate::math::Rotation::IDENTITY), ..FullTransform::IDENTITY };"
CASES="600 0 SBAS,GLONASS,INTEGRATED_GLONASS"
m=src/builders/message.rs
try PropagatorBuilder $m "mu: 3.986005e14 }" "mu: 3.986004418e14 }"
try PropagatorBuilder $m "if message.state[2] == [0.0; 3] { (settings.moon, settings.sun) = (0.0, 0.0); }" ""
try PropagatorBuilder $m "else { message.state[2] = [0.0; 3]; }" "else { settings.moon = 0.0; }"
try PropagatorBuilder $m "Self { world, message, ground: world.ground, frame, law: Law::Fixed(Rotation::IDENTITY), mass: 1000.0" "Self { world, message, ground: world.ground, frame, law: Law::Fixed(Rotation::IDENTITY), mass: 100.0"
CASES="200 0 MEAN"
m=src/builders/propagating.rs
try PropagatorBuilder $m ".attracted(mu, bodies), law)" ".attracted(orbit.mu, bodies), law)"
try PropagatorBuilder $m "{ *given = new; }" "{ _ = (given, new); }"
# a copy after a propagator was made
CASES="500 0 NUMERICAL" try PropagatorBuilder $m "(new.own, new.newton, new.dated) = (self.own.clone(), self.newton, self.dated.clone());" "(new.own, new.dated) = (self.own.clone(), self.dated.clone());"
CASES="500 1 NUMERICAL" try PropagatorBuilder $m "for &id in self.own.iter().chain(&self.newton) { new.all" "for &id in &self.own { new.all"
try PropagatorBuilder $m "new.centre = Some(new.insert(central(new.mu()))?);
                (new" "new.centre = Some(new.insert(central(self.newton.map_or(0.0, |id| self.all[id].value())))?);
                (new"
m=src/builders/named.rs
try PropagatorBuilder $m "for field in [f.zonal, f.tesseral.map(|t| t.0)]" "for field in [f.zonal]"
try PropagatorBuilder $m "let gm = ask.ask(attraction(body, gm)); f.mu = ask.ask(central(forces.mu)); gm" "let gm = ask.ask(attraction(body, gm)); gm"
CASES="200 11 MEAN"
try PropagatorBuilder src/propagator/mean.rs "dsst::Forces { mu: *others, central, ..self.forces }" "dsst::Forces { central, ..self.forces }"
try PropagatorBuilder src/propagator/mean.rs "newtonian: Some(self.forces.mu), " ""
try PropagatorBuilder src/propagator/mean.rs "zonal: Some(*others), " ""
CASES="200 13 MEAN"
try PropagatorBuilder src/dsst.rs "!x.is_elliptic() || !argument::solvable(state[1], state[2], state[5]) {" "!x.is_elliptic() || !argument::solvable(state[1], state[2], 1.0e4 * state[5]) {"
# this ends methods that run away, so that without it one never ends, which proves little
try PropagatorBuilder src/dsst.rs " || !argument::solvable(state[1], state[2], state[5])" ""
CASES="200 0 MEAN"
try PropagatorBuilder src/dsst/observed.rs ".through(given.variables, given.mu)" ".through(given.variables, equations.forces.mu)"
CASES="200 0 NUMERICAL"
try PropagatorBuilder $m "drag.factor = ask.ask(factor(\"global drag factor\").with(drag.factor));" "ask.ask(factor(\"global drag factor\"));"
try PropagatorBuilder $m "light.factor = ask.ask(factor(\"global radiation factor\").with(light.factor));" "ask.ask(factor(\"global radiation factor\"));"
try PropagatorBuilder src/forces/partials/mod.rs "a.driver.selected = true;" ""
try PropagatorBuilder $m "e.move_to(dated(dates, name.as_deref().unwrap_or(prefix), ask));" "dated(dates, name.as_deref().unwrap_or(prefix), ask);"
try PropagatorBuilder $m "self.solid = other(s.mu()).map(|mu| s.attracting(mu));" "other(s.mu());"
try PropagatorBuilder $m "self.ocean = other(o.mu()).map(|mu| o.attracting(mu));" "other(o.mu());"
try PropagatorBuilder $m "self.gravity = other(g.mu).map(|mu| { let mut g = g.clone(); g.mu = mu; g });" "other(g.mu);"
try PropagatorBuilder $m "if f.relativity { f.central.relativity = other(f.mu).or(Some(f.mu)); }" ""
CASES="300 0 NUMERICAL STEPS"
try PropagatorBuilder src/propagation/ode/methods.rs "k[13 + s] = run.slope" "run.slope"
CASES="820 4 MEAN STEPS"
try PropagatorBuilder src/dsst/osculating.rs "if begun && !turned { self.older = Some((self.from, last)); }" "_ = (begun, turned, last);"
try PropagatorBuilder src/dsst/osculating.rs "self.older = self.older.take().filter(|o| if self.forward { o.0 < from } else { o.0 > from });" ""
CASES="500 1 MEAN STEPS" try PropagatorBuilder src/dsst/course.rs "if let Err(why) = self.motion.renew(&points) { self.lose(why); }" "let _ = self.motion.renew(&points);"
try PropagatorBuilder src/dsst/observed.rs "let y = if y[5].is_nan() { [f64::NAN; 7] } else { y };" ""
CASES="200 11 NUMERICAL"
try PropagatorBuilder $m "f.central.relativity = other(f.mu).or(Some(f.mu));" "other(f.mu);"
CASES="200 0 NUMERICAL"
try PropagatorBuilder $m ".with_flow(flow).between(dates.dates())" ".with_flow(flow)"
try PropagatorBuilder $m "now.selected = dates.is_selected(all[k]);" "now.selected = true;"
CASES="500 1 NUMERICAL" try PropagatorBuilder $m "burn.with_thrust(thrust)" "burn"
CASES="400 0 NUMERICAL BURNS" try PropagatorBuilder src/propagation/maneuvers.rs "Self { start, stop, ..self }" "Self { start, stop, first: [start, stop], ..self }"
m=src/builders/propagating.rs
try PropagatorBuilder $m "forces: settled.attracted(mu)" "forces: settled.attracted(orbit.mu)"
try PropagatorBuilder $m "if delta == 0.0 || !changed.selected { continue; }" "if delta == 0.0 { continue; }"
CASES="400 0 NUMERICAL BURNS" try PropagatorBuilder $m "0 => [(2, 0.5 * delta), (3, -delta)]," "0 => [(2, 0.5 * delta), (3, delta)],"
CASES="400 0 NUMERICAL BURNS" try PropagatorBuilder $m "1 => [(2, 0.5 * delta), (3, delta)]," "1 => [(2, delta), (3, delta)],"
CASES="400 0 NUMERICAL BURNS" try PropagatorBuilder $m "2 => [(0, delta), (1, delta)]," "2 => [(0, delta), (1, 0.0)],"
CASES="400 0 NUMERICAL BURNS" try PropagatorBuilder $m "_ => [(0, -(0.5 * delta)), (1, 0.5 * delta)]," "_ => [(0, 0.0), (1, 0.5 * delta)],"
CASES="400 0 NUMERICAL BURNS" try PropagatorBuilder $m "{
                return Err(Error::new(Orekit::InconsistentSelection, four.map(|k| self.all[k].name.as_str().into())));
            }" "{}"
CASES="200000 seed=3"
try OrbitFactory src/orbits.rs "if a <= 0.0 || a.is_nan() {" "if a <= 0.0 {"
CASES= try OrbitFactory src/builders/orbit.rs "ok_or_else(|| Hipparchus::SingularMatrix.into())" "ok_or_else(|| Error::unchecked(\"none\"))"
# builders: intervals between checks
CASES="200 0 KEPLER,TLE,NUMERICAL,FREE"
m=src/events/intervals.rs
try Interval $m "pub const LONGEST: f64 = 1.0e10;" "pub const LONGEST: f64 = 1.0e9;"
try Interval $m "filter(move |&&b| b != a)" "filter(move |_| true)"
try Interval $m "shortest_gap(dates) * 0.5" "shortest_gap(dates)"
try Interval $m "        sorted.sort();
" ""
try Interval $m "[fast::to_radians(-5.0), fast::to_radians(15.0)]" "[fast::to_radians(-5.0), fast::to_radians(20.0)]"
try Interval $m "fast::normalize_angle(mean_anomaly, PI) / mean_motion" "fast::normalize_angle(mean_anomaly, 0.0) / mean_motion"
try Interval $m "(fast::normalize_angle(mean_anomaly, TAU) - PI) / mean_motion" "fast::normalize_angle(mean_anomaly - PI, PI) / mean_motion"
try Interval $m "if dates.len() < 2 { return Self::Constant(LONGEST); }" ""
m=src/events/live.rs
try Interval $m "(TAU + PI - fast::normalize_angle(mean, TAU)) / n" "(TAU - fast::normalize_angle(mean - PI, PI)) / n"
try Interval $m "(TAU - fast::normalize_angle(mean, PI)) / n" "-fast::normalize_angle(mean, -PI) / n"
try Interval $m "+ gap / 2.0" "+ gap"
try Interval $m "fast::max(*fine, delta / (spin + vp / rp))" "fast::max(*fine, delta / (vp / rp))"
try Interval $m "mean_motion(o.values[0], s.mu)" "s.mean_motion()"
CASES="200 0 STORED,ADAPTED" try Interval src/events/intervals.rs "match lookout.why() {" "match None::<Error> {"
CASES="300 0 ADAPTED" one 42 Interval src/events/intervals.rs "Some(why) => Err(why)," "Some(_) => Err(Orekit::UndefinedOrbit.into()),"

# numbers that are integrated beside the motion behind the one interface, and the ways left behind that have them
unset CASES
q=src/propagator/equations.rs l=src/propagation/observed/load.rs x=src/propagator/matrices.rs f=src/propagation/observed/flow.rs k=src/propagator/kept.rs i=src/propagator/integrated.rs n=src/propagator/mean.rs m=src/propagator/formula.rs
CASES="150 0 NUMERICAL"
try PropagatorEquations $q "if waited >= left.len() { break; }" "if waited > 0 { break; }"
try PropagatorEquations $q "{ *rate += more; }" "{ *rate = more; }"
try PropagatorEquations $q "if own.len() < count || more.len() > 7" "let own = { let mut all = own.to_vec(); all.resize(count.max(all.len()), 0.0); all }; if more.len() > 7"
try PropagatorEquations $q "if own.len() < count || more.len() > 7" "if own.len() != count || more.len() > 7"
try PropagatorEquations $q "state.rates.put(e.name(), own);" ""
try PropagatorEquations $q ".get(..e.dimension())" ".get(..e.dimension() + 1)"
try PropagatorEquations $l "const CONTROLLED: usize = 7;" "const CONTROLLED: usize = N;"
try PropagatorEquations $l "self.load.adopt(new).map(|x| joined(&motion, &x))" "self.load.adopt(new).map(|x| joined(&motion, &vec![0.0; x.len()]))"
try PropagatorEquations $l "let mut all = joined(&motion, &y[7..]);" "let mut all: [f64; N] = joined(&motion, &[]);"
try PropagatorEquations $k "if from > count { return" "if from + dimension > count { return"
try PropagatorEquations $k "state.rates.put(name.clone(), rates);" ""
CASES="150 0 MEAN"
try PropagatorEquations $q "{ *rate += more; }" "{ *rate -= more; }"
CASES="1500 0 NUMERICAL"
# only three that wait for each other show it
try PropagatorEquations $q "            waited = 0;" ""
# an attitude that stays as it is after a failure, numbers at an event of a force where a detector has just changed them, and laws that give no number at the start
try PropagatorEquations $q "if self.common.still.get() {" "if false {"
try PropagatorEquations src/propagation/observed.rs " || self.end < 0.0 && self.inner.renews(own)" ""
try PropagatorEquations src/propagation/observed.rs "any(|x| x.is_nan()) || self.inner.goes_on()) {" "any(|x| x.is_nan())) {"
CASES="1500 0 FREE"
try PropagatorEquations src/propagation/ode.rs "{ *sum += weight * k; }" "{ _ = (sum, k, weight); }"
try PropagatorEquations src/propagation/observed/load.rs "const BESIDE: bool = true;" "const BESIDE: bool = false;"
try PropagatorEquations src/propagation/observed.rs "const BESIDE: bool = P::BESIDE;" "const BESIDE: bool = false;"
try PropagatorEquations $q " && (self.see)(t, y, None, Turned::Still).is_err());" ");"
CASES="1500 0 MEAN"
try PropagatorEquations src/propagation/observed.rs "(true, Some(watch)) = (self.inner.lacks_terms(), &self.watch)" "(true, Some(watch)) = (false, &self.watch)"
# the rate of the mass, which mean elements do not have
CASES="1000 31 MEAN"
try PropagatorEquations $i "common.mass_rates = D::NUMERICAL;" ""
# which attitudes a start and a failure leave behind
CASES="2000 43 NUMERICAL"
try PropagatorEquations $i "self.common.still.set(why != Failure::NoForce);" "self.common.still.set(true);"
CASES="4000 51 NUMERICAL"
# a law that looks at the satellite at a date that is no number
try PropagatorEquations src/attitude/guidance.rs "if let From::Course(Course::Orbit(orbit), _) = self.from { orbit.moves_to(self.date)?; }" ""
CASES="4000 91 NUMERICAL"
try PropagatorEquations src/propagator/formula.rs "(!F::SEARCHES || place.is_some() && self.asked(end.date) == place)" "true"
CASES="10000 211 NUMERICAL"
# a detector of an engine that fails ends all at once
try PropagatorEquations src/propagation/mod.rs " || self.watchers.iter().flatten().any(Watching::broken) }
    // at once" " }
    // at once"
CASES="10000 231 NUMERICAL"
# what was wrong first counts
try PropagatorEquations src/propagation/mod.rs "if self.left_range { return [f64::NAN; 7]; }" ""
CASES="10000 241 NUMERICAL"
# an engine's events that step back a little
try PropagatorEquations src/propagation/maneuvers.rs "_ => self.changes.insert(i, (date, on)) }" "_ => self.changes.push((date, on)) }"
CASES="4000 104 NUMERICAL"
# elements that are no numbers after an attitude that is none
try PropagatorEquations src/propagation/mod.rs "!turned.attitude.q0.is_nan() || force.acceleration" "true || force.acceleration"
CASES="1500 0 FREE"
try PropagatorEquations src/propagator/state.rs "acceleration: Vector3::ZERO, ..*s" "..*s"
CASES="4000 51 MEAN"
try PropagatorEquations src/propagator/common.rs "if let Law::Turning(..) = self.law {" "if false {"
CASES="150 0 INTEGRATED"
try PropagatorEquations $l "Pace::Even(length) => Pace::Even(length)" "Pace::Even(length) => Pace::Even(1.1 * length)"

# matrices behind the one interface of all propagators
CASES="2000 251 NUMERICAL"
# a table of attitudes at a date that is no number
try PropagatorEquations src/attitude/table.rs "if date.since(self.start()).is_nan()" "if false"
unset CASES
CASES="150 0 NUMERICAL"
try PropagatorMatrices $x "if !solve(&mut turned(orbit, variables)?, &mut rows, f64::MIN_POSITIVE)" "if false"
try PropagatorMatrices $x "multiply(&self.turning(state)?, &all), _" "all, _"
try PropagatorMatrices $x "a.name.encode_utf16().cmp(b.name.encode_utf16())" "b.name.encode_utf16().cmp(a.name.encode_utf16())"
try PropagatorMatrices $f "for (out, own) in out[3..].iter_mut().zip(own) { *out += own; }" ""
try PropagatorMatrices $f "a * self.sooner[k] * old[k * width + j]" "a * self.sooner[k] * old[j]"
try PropagatorMatrices $q "any(|c| **name == *c.name) => jump.change(&mut x[place], 1)" "any(|c| **name == *c.name) => {}"
try PropagatorMatrices $q "Companion::Matrix(name) if **name == *wanted.name =>" "Companion::Matrix(_) =>"
try PropagatorMatrices $i "if first.data.get(&matrix).is_none()" "if true"
try PropagatorMatrices $i "if state.data.get(&name).is_some() { continue; }" ""
CASES="150 0 MEAN"
try PropagatorMatrices $f "sum + row[k] * m[j + 6 * k]" "sum + row[k] * m[k + 6 * j]"
try PropagatorMatrices $f "{ *out = dot(row, c) + own; }" "{ *out = dot(row, c); }"
try PropagatorMatrices $n "for (s, t) in all.as_flattened_mut().iter_mut().zip(own.elements.as_flattened()) { *s += t; }" ""
try PropagatorMatrices $n "for (s, t) in all.as_flattened_mut().iter_mut().zip(own.parameters.as_flattened()) { *s += t; }" ""
CASES="1000 32 MEAN"
# a column of seven numbers
try PropagatorMatrices $n "is_some_and(|c| c.len() > 6)" "is_some_and(|c| c.len() > 7)"
CASES="2000 71 MEAN"
# derivatives after an event
try PropagatorMatrices src/dsst/course.rs "averaged.keep_reach(reach);" ""
try PropagatorMatrices src/dsst.rs " || self.zonal.as_ref().is_some_and(|z| z.powers > z.reach)" ""
CASES="1000 61 MEAN"
# a propagation that ends where it begins
try PropagatorMatrices $i "self.dynamics.looks(&first)?;" ""
CASES="200 0 NUMERICAL"
# the law sees first what is integrated
try Propagator $i "self.dynamics.first(&from)" "from.path.without_rates()"
CASES="200 0 MEAN"
try Propagator src/propagator/mean.rs "from.orbit().ok_or_else(|| Error::from(Orekit::UndefinedOrbit)).and_then(Orbit::of).and_then(|o| path(" "from.orbit().filter(|_| false).ok_or_else(|| Error::from(Orekit::UndefinedOrbit)).and_then(Orbit::of).and_then(|o| path("
CASES="600 264 NUMERICAL"
# the attitude at an impulse, which comes with its rate
try PropagatorMatrices src/propagation/maneuvers.rs ".filter(|_| !(impulse.own && known))" ""
CASES="1000 61 NUMERICAL"
# a way into the Earth
try PropagatorMatrices src/propagation/mod.rs "(self.guide.is_some() || self.work.inside)" "self.guide.is_some()"
CASES="150 0 FREE"
try PropagatorMatrices $i "column_by_place(from, None, first)" "Ok(*first)"
CASES="150 0 TLE"
try PropagatorMatrices $m "if self.followed.is_empty() && (!F::SEARCHES ||" "if (!F::SEARCHES ||"
CASES="300 0 KEPLER"
try PropagatorMatrices $x "if date == self.date { Ok(()) } else { self.compute(date) }" "self.compute(date)"
try PropagatorMatrices $m "{ open(one).flight = flight.clone(); }" "{ drop(open(one)); }"
CASES="300 0 NAVIGATION"
try PropagatorMatrices $x "self.columns.iter().map(|&k| all[k]).collect()" "self.columns.iter().map(|&k| all[k.max(1) - 1]).collect()"
# what only one of some thousand cases shows
CASES="6000 5071 NUMERICAL"
# a direction without a length beside one that is no number
one 3083 PropagatorEquations src/attitude/moving.rs " && a.norm() != 0.0" ""
CASES="4000 5071 NUMERICAL"
# detectors that need no rate of the attitude
one 2851 PropagatorEvent src/propagation/observed.rs "show(if any { Turned::Whole } else { Turned::Still })" "show(Turned::Whole)"
CASES="4000 21 MEAN"
# short-period terms where the mean elements are no orbit any more
one 2197 PropagatorData src/propagator/kept.rs "Some(short) => path(self.about, &y, Some(&slope)).map(|_| short.add_to(self.dated(date, near), &y))?," "Some(short) => short.add_to(self.dated(date, near), &y),"
CASES="3000 0 NAVIGATION"
# a hyperbola on which Kepler's equation has no solution
one 1602 PropagatorMatrices src/gnss/partials.rs "has_orbit(&state, &found, frame, earth, date.shifted(dt)).then_some(state.map(Triple))" "Some(state.map(Triple))"
CASES="10000 301 NAVIGATION"
# a new state whose attitude fails
one 6705 PropagatorMatrices $m "self.former = before.filter(|_| taken.is_err());" "self.former = None;"
CASES="8000 406 NUMERICAL"
# an engine that turns with the satellite, at the edge of a shadow
one 932 PropagatorMatrices src/propagation/maneuvers.rs "{ let q = self.to_earth_fixed(m.earth, date, work).rotation; law.rotation_with_rate(p, v, [&|| q; 2]) }" "self.attitude(law, true, date, [p, v], m.earth, work),"
CASES="5000 407 MEAN"
# matrices that are read before the first propagation
one 4476 PropagatorMatrices $n "let equations = made(&mut equations, self.forces, mean.date, &first, mean.mass);" "let mut own = None; let equations = if equations.is_none() { made(&mut own, self.forces, mean.date, &first, mean.mass) } else { made(&mut equations, self.forces, mean.date, &first, mean.mass) };"
CASES="8000 404 FREE"
# a kept way that a detector ends although its target cannot be reached
one 5480 PropagatorEquations $m "if to.date == target && !self.formula.reaches(target)" "if !self.formula.reaches(target)"
CASES="12000 302 NUMERICAL"
# derivatives of an orbit that are singular
one 4644 PropagatorEquations src/orbits/orbit.rs "if x.contains(&0.0) {" "if false {"
one 4644 PropagatorEquations $m " || s.position().norm_sq() > 1.0e60 && s.motion().is_err();" ";"
CASES="3000 5001 NUMERICAL"
# what failed first, a force or the state, decides whether the attitude stays; the law is asked before the forces
e=src/propagation/mod.rs
one 1961 PropagatorEquations $e "if self.work.inside || self.work.failed {" "if self.work.inside {"
one 409 PropagatorEquations $e "if !none && self.orbit(y, None).is_none() { return Fault::State; }" ""
one 1386 PropagatorEquations $e "if self.foreseen { Fault::State } else { Fault::Neither }" "Fault::Neither"
one 1386 PropagatorEquations $e "self.unasked.map_or(self.variables.solved(), |fails| fails(date, std::array::from_fn(|i| y[i])))" "self.variables.solved()"
one 1341 PropagatorEquations $e "if self.fault != Some(Fault::Force) { self.fault = Some(fault); } }" "self.fault = Some(fault); }"
one 1882 PropagatorEquations $e "work.failed |= pushed.x.is_nan() && drag.refuses(date, ground.down().position(p), &ground.spin, &mut work.seasons);" ""
one 1406 PropagatorEquations src/forces/mod.rs "Self::Light(light) => light.fails(s)," "Self::Light(_) => true,"
one 1961 PropagatorEquations src/forces/mod.rs "atmosphere.refuses(ground.earth, ellipsoid, s.date, ground.down().position(s.p), &ground.spin, seasons)," "false,"
CASES="3000 5001 INTEGRATED_GLONASS"
one 305 PropagatorEquations $q "if !self.still { (self.see)(t, y, None, Turned::Whole)?; }" ""
CASES="12000 5044 NUMERICAL"
# equations that fail at the start, before a detector hears of it
one 3781 PropagatorEquations $l "loaded.ready = Some(loaded.slope(0.0, &y));" ""
CASES="12000 5010 NUMERICAL"
one 7083 PropagatorEquations $e "return if turned { Fault::Force } else { Fault::State };" "return Fault::Force;"
# axes along vectors whose products are infinite
one 9544 PropagatorEquations src/attitude/law.rs ".filter(|q| !q.q0.is_nan() || span(seen)).ok_or_else(no_axes)?" "?"
one 11418 PropagatorEquations $e "none && !self.refused(y) && self.turns_nowhere(date, y)" "none && self.turns_nowhere(date, y)"
one 7924 PropagatorEquations src/propagator/common.rs "if self.date.0.is_nan() { return Err(Error::new(Orekit::NoDataGenerated, [self.date.into()])); }" ""
one 3822 PropagatorEquations src/orbits/orbit.rs "Variables::Keplerian(_) => return Ok(())," "Variables::Keplerian(_) => no_argument(Origin::Latitude),"
one 4893 PropagatorEquations src/attitude/moving.rs "across.norm() != 0.0 && across.normalize().cross(a).norm() != 0.0" "across.norm() != 0.0"
one 4893 PropagatorEquations src/attitude/law.rs ".filter(|m| !m.rotation.q0.is_nan() || span([body.position - s.position, *sky])).ok_or_else(no_axes)?" "?"
CASES="12000 5002 NUMERICAL"
one 3161 PropagatorEquations src/lof.rs "square != 0.0 && (square != f64::INFINITY || across.iter().any(|x| x.is_infinite()))" "square != 0.0"
CASES="12000 5008 NUMERICAL"
# elements that are no orbit though some are no numbers, and an eccentricity that is none
one 4601 PropagatorEquations $e "&& (self.refused(y) || self.fails_nowhere(date, y))" "&& self.fails_nowhere(date, y)"
one 5929 PropagatorEquations src/orbits/orbit.rs "Variables::Keplerian(Anomaly::Mean) if self.values[1] > 1.0 && self.position.x.is_nan() &&" "Variables::Keplerian(Anomaly::Mean) if self.position.x.is_nan() &&"
# no state for the answer to an event
one 613 PropagatorEquations $e "let Some((met, response)) = response else { self.ends(Fault::Force); return" "let Some((met, response)) = response else { self.left_range = true; return"
CASES="12000 5012 NUMERICAL"
one 1031 PropagatorEquations src/attitude/guidance.rs "if self.date.0.is_nan() { return Err(Error::new(Orekit::NoDataGenerated, [self.date.into()])); }" ""
CASES="12000 5021 NUMERICAL"
one 7164 PropagatorEquations $e "Some(Fault::Force) => self.variables != Variables::Cartesian, _ => false" "_ => false"
one 3297 PropagatorEquations $e "None if self.left_range && !self.work.inside => Failure::Singular," ""
one 3687 PropagatorEquations src/propagation/sunlight.rs " && !satellite.norm().value().is_nan()" ""
CASES="12000 5023 NUMERICAL"
one 5566 PropagatorEquations $e "if slope[3..6].iter().any(|a| !a.is_finite()) { slope[..6].fill(f64::NAN); }" ""
CASES="12000 5025 NUMERICAL"
one 10772 PropagatorEquations $e "self.foreseen || self.fault == Some(Fault::Neither)" "self.fault == Some(Fault::Neither)"
CASES="12000 5027 NUMERICAL"
one 1259 PropagatorEquations src/attitude/moving.rs "if v.norm() == 0.0 { Err(super::no_axes()) }" "if false { Err(super::no_axes()) }"
CASES="12000 5028 NUMERICAL"
one 2360 PropagatorEquations src/lof.rs "a.0 != [0.0; 3] && square != 0.0" "square != 0.0"
CASES="12000 5044 NUMERICAL"
one 2245 PropagatorEquations $e "Orbit::new(self.variables, std::array::from_fn(|i| y[i]), self.forces.mu).ok().is_none()" "Orbit::with_rates(self.variables, std::array::from_fn(|i| y[i]), [0.0; 6], self.forces.mu).ok().is_none()"
one 7225 PropagatorEquations src/propagation/events.rs "if track.is_lost() { return Err(Lost::asked(to.0)); }" ""
one 10455 PropagatorEquations src/propagator/formula.rs "        let date = own;" "        let _ = own;"
CASES="12000 5047 NUMERICAL"
one 5517 PropagatorEquations $e "if none && self.variables.solved() && y[..6].iter().any(|y| y.is_nan())" "if false"
one 9128 PropagatorEquations src/propagation/maneuvers.rs "law.has_no_axes(q)) && !y.iter().any(|y| y.is_nan());" "law.has_no_axes(q));"
CASES="5000 5052 NUMERICAL"
one 88 PropagatorEvent src/events/scene.rs "o.angle_alone(kind)).unwrap_or_else(|why| self.fails(why));" "o.angle(kind)).map_or_else(|why| self.fails(why), |x| x.0);"
CASES="12000 5045 NUMERICAL"
one 2202 PropagatorEquations src/attitude/law.rs "both(directions, s, sun, ellipsoid, earth.rotation).is_ok_and(span)" "s.velocity.x.is_nan()"
unset CASES
n=src/gnss/ntrip.rs
try Ntrip $n "for number in [0, message.number] {" "for number in [message.number] {"
try Ntrip $n "|| (tries, delay) = (0, self.retries.delay)" "|| tries = 0"
try Ntrip $n "delay *= self.retries.factor;" ""
try Ntrip $n "rint(delay * 1000.0) as u64" "(delay * 500.0) as u64"
try Ntrip $n "bytes.drain(..used);" "bytes.clear();"
try Ntrip $n "if data.is_empty() && self.skip_empty { return Ok(()); }" ""
try Ntrip $n "if angle >= 0.0 { plus }" "if angle > 0.0 { plus }"
try Ntrip $n "fixed(60.0 * (degrees - whole as f64), 7, 4)" "fixed(60.0 * (degrees - whole as f64), 6, 4)"
try Ntrip src/gnss/ntrip/table.rs "while parts.last().is_some_and(|p| p.is_empty()) { parts.pop(); }" ""
try Ntrip src/gnss/ntrip/table.rs "rest.bytes().all(|b| b == b' ')" "rest == \" +\""
n=src/frames/prediction.rs
try EopPrediction $n "coefficients[0] = value(last);" ""
try EopPrediction $n "let leaps = if before.is_nan() { 0 }" "let leaps = if true { 0 }"
try EopPrediction $n "lod: -JULIAN_DAY * rate" "lod: JULIAN_DAY * rate"
try EopPrediction $n "for i in 0..rint(seconds / JULIAN_DAY) as i32 {" "for i in 0..(seconds / JULIAN_DAY) as i32 {"
try EopPrediction $n "exp(e.date.since(last.date) / self.memory)" "exp(-(last.date.since(e.date)) * (1.0 / self.memory))"
n=src/time/text.rs
try Calendar $n "- i64::from(time.seconds < 0);" "- i64::from(time.seconds < 0 && time.seconds % 86400 != 0);"
try Calendar $n ".len().max(3)])" ".len().max(1)])"
try Calendar $n "let nanos = (t.second.attos + 500_000_000) / 1_000_000_000;" "let nanos = t.second.attos / 1_000_000_000;"
try Calendar $n "i64::from(x - x.floor() >= 0.5)" "i64::from(x - x.floor() > 0.5)"
try Calendar $n "if whole % 86400 < 0 || fraction < 0 { return Err(not_in_day(TimeOffset::new(whole % 86400, fraction))); }" "if whole < 0 || fraction < 0 { return Err(not_in_day(TimeOffset::new(whole % 86400, fraction))); }"
try Calendar $n "decimals.trim_end_matches('0').trim_end_matches('.'))" "decimals.trim_end_matches('0'))"
n=src/time/calendar.rs
try Calendar $n "} else if days > 363 {" "} else if days > 364 {"
try Calendar $n "if week == date.week() && day == date.day_of_week()" "if day == date.day_of_week()"
try Calendar $n "day > 0 && date.year == year" "day > 0"
try Calendar $n "let cycles = (self.year - 2000).div_euclid(400);" "let cycles = (self.year - 2000) / 400;"
try Calendar src/time/interpolation.rs "h.sample(s.at.since(at), &[[s.value], [s.rate]])" "h.sample(s.at.since(at), &[[s.value]])"
try Calendar src/math/sexagesimal.rs "if angle < 0.0 { -1 }" "if angle <= 0.0 { -1 }"
n=src/ccsds/token.rs
try MessageSettings $n "t.unit.filter(|_| t.units != Units::Standard)" "t.unit"
try MessageSettings $n "|| t.units == Units::Strict && !unit.same_scale(&standard)" ""
try MessageSettings $n "&& t.content.as_ptr() == empty" ""
try MessageSettings src/ccsds/turn.rs "vec![q.q1, q.q2, q.q3, q.q0]" "vec![q.q0, q.q1, q.q2, q.q3]"
try MessageSettings src/ccsds/turn.rs "(0..9).map(|i| m[i % 3][i / 3])" "(0..9).map(|i| m[i / 3][i % 3])"
n=src/propagation/field/gnss.rs
try FieldMessage $n "if self.broadcast.system == System::Galileo { change(self.health) }" "if false { change(self.health) }"
try FieldMessage $n "[c0 + dt * (c1 + dt * c2), " "[c0 + dt * c1 + dt * dt * c2, "
n=src/ephemeris/made.rs
try MadeFiles $n "if samples < 2 { return" "if samples < 1 { return"
try MadeFiles $n "let last = |a: &'_ AttitudeSegment, b: &'_ AttitudeSegment| a.start() > b.start();" "let last = |a: &'_ AttitudeSegment, b: &'_ AttitudeSegment| a.start() >= b.start();"
n=src/sp3/moved.rs
try MadeFiles $n "if middle.is_empty() || !before.ends_with" "if !before.ends_with"
try MadeFiles $n "rate: if self.has_velocity { s.rate[3] } else { f64::NAN }" "rate: s.rate[3]"
try MadeFiles src/sp3/write.rs ".filter(|t| t.len() == width)" ""
n=src/gnss/attitude/field.rs
try FieldGnssAttitude $n "if beta.value().abs() < NEAR_PLANE { self.beta_at(&turn.start)? }" "if false { self.beta_at(&turn.start)? }"
try FieldGnssAttitude $n "turn.set_end(self.at.shifted(dt), date);" ""
try FieldGnssAttitude $n "Block::GpsIIF { .. } => (last - first) / turn.duration," "Block::GpsIIF { .. } => T::from(rate),"
try FieldGnssAttitude $n "let delta = Timed::copysign(delta, -delta.d.value());" "let delta = Timed::copysign(delta, delta.d.value());"
try InitialOrbit src/estimation/initial.rs "found[usize::from(revolutions > 0 && !posigrade)]" "found[0]"
n=src/crd.rs
try Crd $n "None => self.configuration.iter().find(|c| c.kind == 0) }" "None => self.configurations().into_iter().find(|c| c.kind == 0) }"
try Crd $n "s.system.eq_ignore_ascii_case(id)" "s.system == id"
try GnssFiles src/gnss/observation.rs "0.5 * self.header.interval" "0.9 * self.header.interval"
try GnssFiles src/gnss/observation.rs "if offsets.iter().all(|o| o.bias == 0.0) { return None; }" ""
try EphemerisFile src/ephemeris/iirv.rs "&[8, 5, 4, 8, 3]" "&[8, 4, 5, 8, 3]"
m=src/estimation/filter.rs
try Estimation $m "add(&mut difference, &self.noise);" "for (i, row) in difference.iter_mut().enumerate() { row[i] += 1.0; }"
try Estimation $m "&by_transposed(&by_transposed(&gain, &transposed(&self.noise), dot_in_pieces), &gain, dot_in_blocks)" "&by_transposed(&gain, &gain, dot_in_blocks)"
try Estimation $m "|m, x, y| m * x / y)" "|m, x, y| m * (x / y))"
try Estimation $m "|m, x, y| m * x * y)" "|m, x, y| m * (x * y))"
try Estimation $m "self.last = (!left_out).then_some(" "self.last = true.then_some("
try Estimation src/estimation/several.rs "c[i][j] / (o.sigma[i] * o.sigma[j])" "c[i][j] / o.sigma[i] / o.sigma[j]"
try SeveralEstimation src/estimation/several.rs "row[first + j] = c[i][j]" "row[j] = c[i][j]"
try SeveralEstimation src/math/matrix.rs "any(|d| d.abs() <= threshold) { return false; }" "any(|d| !(d.abs() > threshold)) { return false; }"
try Estimation src/estimation/unscented.rs "add(&mut difference, &numbers.noise);" "for (i, row) in difference.iter_mut().enumerate() { row[i] += 1.0; }"
try Estimation src/estimation/unscented.rs "self.last = None;" ""
m=src/estimation/batch.rs
try Estimation $m "(1.0 - rms(now) / rms(before)).abs()" "(1.0 - rms(before) / rms(now)).abs()"
try Estimation $m "< most.abs()" "< most"
try Estimation $m "(a - b).abs() > symmetry * a.abs().max(b.abs())" "a != b"
try Estimation $m "columns[i][i] <= least" "columns[i][i] <= 0.0"
try Estimation $m "let mut columns = transposed(&inverse);" "let mut columns = inverse;"
try Estimation $m "Some(known) => known.and(&columns, &residuals)," "Some(_) => Known { columns, residuals },"
try Estimation $m "let known = match before { Some(known) => known.and(&e.columns, &e.residuals), None =>" "let known = match before { Some(_) | None =>"
try MeanEstimation src/estimation/mean.rs "for (x, c) in row.iter_mut().zip(c[j]) { *x += c; }" "row[j] += c[j][j]"
try MeanEstimation src/estimation/mean.rs ".unscaled(scales, &o.sigma[..width])" ""
# elements that are no numbers have no place
CASES="41 extended: all 4x4 with own values with parameters"
try MeanEstimation src/estimation/mean.rs "if o.angle(Anomaly::Eccentric).is_nan() {" "if false {"
unset CASES
try InitialOrbit src/estimation/initial.rs "(n * n * n).inverse() * (mu / 12.0)" "(n * n * n).inverse() * mu / 12.0"
try InitialOrbit src/frames/tree/states.rs "if at_station { FRAC_PI_2 - first } else { first }" "first"
CASES="100 series"
try FieldFrame src/bodies/sun.rs "(c * -2.499 - c2 * 0.021 + 149.619)" "(c * -2.499 + (c2 * -0.021 + 149.619))"
try FieldFrame src/bodies/moon.rs "let along = f + longitude - mean" "let along = f + (longitude - mean)"
try FieldFrame src/propagation/field/measures.rs "self.position(&at.accelerating())" "self.position(&at.shifted(1e-9).accelerating())"
try FieldFrame src/propagation/field/measures.rs "-Derivative2::<T>::from(-v)" "v.into()"
unset CASES
m=src/frames/shift.rs
CASES="400 estimated"
try FieldGround $m "date.since_epoch(self.since) * self.rate + self.offset }" "date.since_epoch(self.since) * self.rate }"
try FieldGround $m "none - self.pole[0].rate" "T::from(self.pole[0].rate)"
try FieldGround $m "known + self.meridian.field_at(date) / RATE" "known - self.meridian.field_at(date) / RATE"
try FieldGround $m "let origin = Triple::fixed(tree.plain().transform::<StaticTransform>(station, body, date.date).position(offset));" "let origin = Triple::fixed(tree.plain().transform::<StaticTransform>(station, body, date.date).position(Vector3::ZERO));"
CASES="400 messages"
try FieldGround src/propagation/field/state.rs "if into_body { turn } else { turn.revert() }" "turn"
m=src/measurements/apparent.rs CASES="400 apparent"
try FieldGround $m "turned(angles, observer - barycenter)" "turned(angles, barycenter - observer)"
try FieldGround $m "(sum + between) / (sum - between)" "(sum + between) / (sum + between * -1.0000001)"
try FieldGround $m "velocity.times(1.0 / C)" "Triple::fixed(velocity.plain()).times(1.0 / C)"
unset CASES
try FieldTransform src/frames/transform.rs "-2.0 * (w[next] * m[last][i] - w[last] * m[next][i])" "2.0 * (w[last] * m[next][i] - w[next] * m[last][i])"
try FieldTransform src/frames/field.rs "m[6 + j][3 + i] = still[j][i] * 2.0;" "m[6 + j][3 + i] = still[j][i];"
try EopFiles src/frames/eop.rs "Some(b'P') => EopKind::Predicted" "Some(b'P') => EopKind::Rapid"
try EopFiles src/frames/eop.rs "[(134..154, 16..55), (154..165, 57..78), (165..185, 95..134)]" "[(134..154, 16..134), (154..165, 57..134), (165..185, 95..134)]"
try EopFiles src/frames/eop_files.rs "(a.itrf, a.kind) = (b.itrf, b.kind);" "a.itrf = b.itrf;"
try EopFiles src/frames/eop_files.rs "[EopKind::Rapid, EopKind::Final, EopKind::Predicted," "[EopKind::Rapid, EopKind::Final, EopKind::Rapid,"
try Calendar src/time/field.rs "linear_combination([BESSELIAN_YEAR, JULIAN_DAY, JULIAN_DAY], [year - 1900.0, -36525.0, 0.31352])" "(BESSELIAN_YEAR * (year - 1900.0) + (JULIAN_DAY * -36525.0 + JULIAN_DAY * 0.31352))"
try Calendar src/time/offset.rs "x.wrapping_mul(10).wrapping_add((b - b'0') as i32)" "x.saturating_mul(10).saturating_add((b - b'0') as i32)"
try Ccsds src/ccsds/tdm.rs "Some(\"s\") => raw * SPEED_OF_LIGHT, _ => units(raw)" "_ => units(raw)"
try MessageSettings src/ccsds/ndm.rs "Some(filter) => filter(&t, &mut add), None" "Some(_) => add(&t), None"
try MessageSettings src/ccsds/ndm.rs 'content.is_empty() && t.content.as_ptr() == content.as_ptr() { return Err(Error::unchecked(format!("line {}: empty comment", t.line))); }
                    if !ndm' 'content.is_empty() { return Err(Error::unchecked(format!("line {}: empty comment", t.line))); }
                    if !ndm'
try MessageSettings src/ccsds/ndm.rs 'content.is_empty() && t.content.as_ptr() == content.as_ptr() { return Err(Error::unchecked(format!("line {}: empty comment", t.line))); }
                    if !ndm' "!ndm"
try MessageSettings src/ccsds/ndm.rs "one.as_bytes(), of_messages, defaults" "one.as_bytes(), times, defaults"
# nothing is evaluated after a detector has failed
CASES="15000 601 NUMERICAL"
one 6046 PropagatorEquations src/propagation/observed.rs "if self.failed.is_some() || self.watch.as_ref().is_some_and(|w| w.look.broken()) {" "if self.failed.is_some() {"
# a new state long before the latest steps
CASES="6000 5007 MEAN"
one 3417 PropagatorEquations src/dsst/osculating.rs "if let (true, Some(all)) = (self.kept," "if let (true, Some(all)) = (false,"
CASES="8000 602 MEAN"
# harmonics that came into resonance after the matrices were read, and others that did not have terms then
one 6889 PropagatorMatrices src/propagator/mean.rs "terms.partials_for(mean.date, &here, now.as_deref())" "terms.partials_for(mean.date, &here, None)"
one 6756 PropagatorMatrices src/dsst/osculating.rs "else { return (sum, false) };" "else { return (sum, true) };"
CASES=20 m=src/control/field.rs
try FieldControl $m "(gain.square() + twice.square()).sqrt()" "(twice.square() + gain.square()).sqrt() * (1.0 + f64::EPSILON)"
try FieldControl $m "Cost::Fuel { .. } => self.mass.inverse() * force," "Cost::Fuel { .. } => force / self.mass,"
try FieldControl $m "xz * lx + yz * ly + own(z2) * lz" "own(z2) * lz + yz * ly + xz * lx"
try FieldControl $m "faster.cross(p)]" "p.cross(faster)]"
try FieldControl $m "Triple(from_fn(|i| pull(i + 3)))" "Triple(from_fn(|_| T::ZERO))"
try FieldControl $m "&FieldEpoch::from(date.date)" "&FieldEpoch { date: date.date, shift: FieldGradient::fixed(date.shift) }"
try FieldControl $m "!self.flow.is_zero()" "self.flow.value() != 0.0"
try FieldControl $m "let f = self.gain(0.0); if f.value() < 0.0 { T::ZERO } else { f }" "self.gain(0.0)"
unset CASES
CASES=100 m=src/atmosphere/msis.rs g=src/atmosphere/gradient/msis.rs
try MsisSettings $m "matches!(value.abs(), 1 | 2)" "value.abs() == 1"
try MsisSettings $m "(value == 1, value > 0)" "(value == 1, value == 1)"
try MsisSettings $m "p[85] * cross(6) * b) + p[83]" "p[85] * cross(5) * b) + p[83]"
try MsisSettings $m "2 | 9 => on(20) * on(22), _ => on(22)" "2 => on(20) * on(22), _ => on(22)"
try MsisSettings $m "let later = g2 * ex + g3 * ex2 + g4 * ex3;" "let later = g2 * ex + (g3 * ex2 + g4 * ex3);"
try MsisSettings $m "if mixed { o2 *= correction2(" "{ o2 *= correction2("
try MsisSettings $g "if ex.value() > 0.99999 { T::from(0.99999) } else { ex }" "if ex.value() > 0.9999 { T::from(0.9999) } else { ex }"
try MsisSettings $g "(ex * ex2, ex2.square())" "(ex * ex2, ex * ex * ex * ex)"
try MsisSettings $g "p[132] + 1.0) * row(1, [2, 4, 6], [52, 98, 67])" "p[132] + 1.0) * row(1, [2, 4, 6], [52, 67, 98])"
try MsisSettings src/atmosphere/weather.rs "if date < self.last_observed.shifted(DAY)" "if date < self.last_observed"
try MsisSettings src/atmosphere/weather.rs "mean(ago(36.0))?])" "mean(ago(33.0))?])"
try MsisSettings src/atmosphere/mod.rs "solar_time = (PI + fast::atan2(sun.x * p.y - sun.y * p.x" "solar_time = (PI + fast::atan2(sun.y * p.x - sun.x * p.y"
try MsisSettings src/atmosphere/gradient/mod.rs "+ PI) / T::from(PI) * 12.0" "+ PI) / PI * 12.0"
unset CASES
CASES=100 m=src/estimation/built.rs
try BuiltEstimation $m "steps.into_iter().filter(|dt| *dt != 0.0).try_fold(state.clone(), |s, dt| s.shifted(dt))?" "Some(state.clone())?"
try BuiltEstimation $m "if state.date == tle.epoch { return self.at_start(); }" "return self.at_start();"
try BuiltEstimation $m "made.at_start()?.map_or(by, |first| multiply(&by, &first))" "made.at_start()?.map_or(by, |_| by)"
try BuiltEstimation $m "if step.forward() { date > end } else { date <= end }" "if step.forward() { date > end } else { date < end.shifted(-0.5) }"
try BuiltEstimation $m "filter(|(_, s)| s.0 < self.six.len())" "filter(|_| true)"
try BuiltEstimation $m "self.builder.mass = state.mass;" ""
try BuiltEstimation $m "if !back(&mut columns) { return Err(singular()); }" ""
try BuiltEstimation $m "if i > 0 { self.builder.reset(first.orbit()" "if i > 1 { self.builder.reset(first.orbit()"
try BuiltEstimation $m "self.builder.set_numbers(&self.builder.numbers())?;
        Ok(predicted.into_iter().zip(corrected).map(|(predicted, corrected)| Filtered { predicted, corrected, left_out }).collect())" ""
try BuiltEstimation $m "let orbit = Orbit::from_motion(Variables::Cartesian, orbit.position" "let orbit = Orbit::from_motion(orbit.variables, orbit.position"
try BuiltEstimation $m "if kind != Variables::Cartesian { change = Some" "if false { change = Some"
CASES= try "BuiltEstimation 40 NAVIGATION" src/estimation/built.rs "builder.columns().unwrap_or_default();" "builder.columns().ok_or_else(no_derivatives)?;"
unset CASES
unset CASES
CASES="10000 604 MEAN"
# a shifted detector at a state with fewer numbers than rates
one 9119 PropagatorEquations src/events/lookout.rs "self.detectors[k].measure.shifts() && !s.numbers_shift()" "false"
# matrices of propagators from builders, also where Orekit loses the derivatives of an engine and goes on
CASES="500 7 NUMERICAL MATRICES"
one 172 PropagatorBuilder src/propagation/partials/beside.rs "motion.blind = true;" ""
one 172 PropagatorBuilder src/propagation/ode/methods.rs "slope[..controlled].iter()" "slope.iter()"
one 209 PropagatorBuilder src/propagation/ode/methods.rs "run.step.y1.iter().any(|x| x.is_nan())" "run.step.y1[..P::CONTROLLED].iter().any(|x| x.is_nan())"
one 185 PropagatorBuilder src/propagation/observed/flow.rs "[0.0, 0.0, 0.0, x, y, z].iter().enumerate()" "[0.0, 0.0, 0.0, x, y, z].iter().enumerate().skip(3)"
CASES="60 7 NUMERICAL MATRICES"
try PropagatorBuilder src/builders/named.rs "Numerical::first_matrix_of(self.variables, from, first)" "Ok(*first)"
try PropagatorBuilder src/builders/named.rs "Numerical::first_column_of(self.variables, from, first)" "Ok(*first)"
try PropagatorBuilder src/builders/named.rs "Numerical::harvester_of(self.variables, wanted)" "Numerical::harvester_of(Variables::Cartesian, wanted)"
CASES="100 3 MEAN MATRICES"
one 79 PropagatorBuilder src/builders/named.rs "drag.factor = ask.ask(factor(\"global drag factor\").with(drag.factor));
    drag.coefficient = ask.ask(" "let factor = ask.ask(factor(\"global drag factor\").with(drag.factor));
    drag.coefficient = factor * ask.ask("
CASES="60 3 TLE MATRICES"
try PropagatorBuilder src/propagator/impelled.rs "{ self.flight.matrices(wanted) }" "{ self.flight.matrices(Wanted { columns: Vec::new(), ..wanted }) }"
m=src/signal.rs
CASES=2000
try Signal $m "rounds > 10 ||" "rounds > 1 ||"
try Signal $m "<= 2.0 * delay.ulp()" "<= 4096.0 * delay.ulp()"
try Signal $m "self.0.close(rounds + 1, previous, delay)" "self.0.close(rounds, previous, delay)"
try Signal $m "let date = guess.shifted(self.to_receiver" "let date = sent.date.shifted(self.to_receiver"
try Signal $m "let date = guess.shifted_by(self.field_to_receiver" "let date = sent.date.shifted_by(self.field_to_receiver"
try Signal $m "Some(guesses.map_or(date, |g| g[1]))" "Some(guesses.map_or(received.date, |g| g[1]))"
try Signal $m "guesses.map(|g| g[0]))?])" "guesses.map(|g| g[1]))?])"
try Signal $m "(received.position - emitter(&received.date)?).norm() * -PER_METRE" "-(received.position - emitter(&received.date)?).norm() * PER_METRE * 0.5"
try Signal $m "mover(&guess.shifted_by(shift(delay)))?.distance(there)" "there.distance(mover(&guess.shifted_by(shift(delay)))?)"
CASES=6000
# a relay with elements for which Kepler's equation has no solution
try Signal src/orbits/orbit.rs "{ orbit.angle_alone(Anomaly::Eccentric)?; }" "{}"
CASES=60
# a relay whose own leg is known although the emitter has no position
try Signal src/ffi/signals.rs "tree.position(self.frame, to, date, p) })" "tree.position(self.frame, to, date, p) }).filter(|p| !p.x.is_nan())"
CASES=1000
try Signal src/propagation/field/laws.rs "Triple::fixed(self.position), Triple::ZERO)?.1)" "Triple::fixed(self.position), Triple::ZERO)?.1.scale(T::ONE + f64::EPSILON))"
try Signal src/frames/tree/field_states.rs "Ok(self.position_velocity(from, to, &orbit.at, place.position, place.velocity)?.1)
    }

    /// The position at another" "Ok(self.position_velocity(from, to, date, place.position, place.velocity)?.1)
    }

    /// The position at another"
try Signal src/frames/tree/states.rs "Ok(self.position_velocity(from, to, given," "Ok(self.position_velocity(from, to, date,"
try Signal src/propagation/field/laws.rs "acceleration: Triple(p.map(|x| x.dd))" "acceleration: Triple(p.map(|x| x.dd * 0.5))"
m=src/propagation/gravity/field.rs
CASES="3 gravity"
try FieldForce $m "let over = r.inverse() * n as f64;" "let over = (r / n as f64).inverse();"
try FieldForce $m "- u2 * p2[n] * row.h[k];" "- u2 * row.h[k] * p2[n];"
m=src/propagation/field/forces/gravity.rs
try FieldForce $m "if at.has_zero_field() && are_variables(&p.0) {" "if false {"
try FieldForce $m "all(|(i, x)| (1..T::COUNT).all(|k| x.nth(k) == f64::from(u8::from(k == i + 1))))" "all(|(i, x)| x.nth(i + 1) == 1.0)"
CASES="6 body"
try FieldForce $m "sight.unit()?.by(gm / sight.norm_sq()) + body.acceleration" "sight.by(gm / (sight.norm_sq() * sight.norm())) + body.acceleration"
try FieldForce $m "Seen::Alone => {" "Seen::Alone if false => unreachable!(), Seen::Alone => { let at = crate::time::FieldEpoch::from(at.date);"
CASES="6 Lense"
try FieldForce $m "let j = pole.times(9.8e8);" "let j = Triple::fixed(pole.plain()).times(9.8e8);"
CASES="6 de Sitter"
try FieldForce $m "self.earth.stamped_at(tree, &state.at(), self.sun)?.place" "self.earth.stamped_at(tree, &state.at(), state.frame())?.place"
CASES="6 inertial"
try FieldForce $m "turn.rotation.apply(origin.acceleration) - own" "turn.rotation.apply(origin.acceleration)"
CASES="6 tides"
try FieldForce $m "sum = Some(sum.map_or(a, |sum| sum + a));" "sum = Some(sum.unwrap_or(Triple::ZERO) + a);"
m=src/propagation/field/forces/craft.rs
CASES="6 panels"
try FieldForce $m "if panel.two_sided || along.value() < 0.0 { add" "if along.value() < 0.0 || along.value() > 0.0 { add"
try FieldForce $m "let f = k * (panel.drag * panel.area) * along;" "let f = k * panel.drag * panel.area * along;"
CASES="8 sunlight"
try FieldForce $m "let across = along * (-2.0 * panel.area)" "let across = along * -2.0 * panel.area"
try FieldForce $m "push((-ones(*absorption) + 1.0) * (-ones(*specular) + 1.0) * (4.0 / 9.0) + 1.0)" "push((-ones(*absorption) + 1.0) * (4.0 / 9.0) * (-ones(*specular) + 1.0) + 1.0)"
m=src/propagation/field/forces/air.rs
CASES="12 drag"
try FieldForce $m "if by_state && self.differences {" "if false {"
try FieldForce $m "if by_state || matches!(self.atmosphere, Atmosphere::HarrisPriester { .. }) {" "if by_state {"
m=src/propagation/field/forces/light.rs
CASES="8 sunlight"
try FieldForce $m "for j in i + 1..hiding.len() {" "for j in 0..0 {"
try FieldForce $m "from_sun.by(share * self.reference / r2 / r2.sqrt())" "from_sun.by(share * self.reference / (r2 * r2.sqrt()))"
try FieldForce $m "let wide = if umbra { T::abs((along * sine - radius) / cosine) }" "let wide = if umbra { T::abs((along * sine + radius) / cosine) }"
try FieldForce $m "Some((date, frame)) if last.sun.is_none() && date == at.date =>" "Some((date, frame)) if false && date == at.date =>"
CASES="6 Earth"
try FieldForce $m "d2 * PI * d2 * (seen(outer)" "d2 * d2 * PI * (seen(outer)"
m=src/time/timeline.rs
CASES="300 spans"
try FieldOrbit $m "self.known[0] = self.known[0].max(self.spans[1].0);" ""
try FieldOrbit $m "GiveUp::Farthest => at.since(first) >= last.since(at)" "GiveUp::Farthest => at.since(first) > last.since(at)"
try FieldOrbit $m "let met = self.spans[k + 1..].iter().take_while(|s| s.0 <= to).count();" "let met = self.spans[k + 1..].iter().take_while(|s| s.0 < to).count();"
try FieldOrbit $m "if to == Epoch::PAST_INFINITY { self.spans.drain(..self.at); self.at = 0; }" ""
m=src/time/spans.rs
try FieldOrbit $m "if to.date == Epoch::FUTURE_INFINITY { self.later.truncate(k); }" ""
try FieldOrbit $m "self.known[1] = self.known[1].min(date.date); }" "}"
unset CASES
m=src/attitude/framed/field.rs
CASES=250
try FieldAttitude $m "samples.push(StampedPlace { at: at.date.into()," "samples.push(StampedPlace { at,"
try FieldAttitude $m "if place.acceleration.0.iter().all(|a| a.is_zero()) { return" "if false { return"
try FieldAttitude $m "Ok(StampedPlace { at: seen.at," "Ok(StampedPlace { at: seen.at.date.into(),"
try FieldAttitude $m "Ok(match centre { Some(change) if !tree.leaves(to, body, at) =>" "Ok(match centre { Some(change) if tree.leaves(to, body, at) =>"
try FieldAttitude $m "done(to, FieldTurn::aligning([sight.normalized(), normal.normalized()], [z, y], 1.0e-9))" "done(to, FieldTurn::aligning([sight.normalized(), normal], [z, y], 1.0e-9))"
try FieldAttitude $m "done(if to == *frame { turn } else { combined(turned(tree, to, *frame, at)?, turn) })" "relative(*frame, turn)"
try FieldAttitude $m "Ok(next(rotation, axes(tree, *frame, to, at)?))" "Ok(next(axes(tree, to, *frame, at)?, rotation))"
try FieldAttitude $m "v * v2 + (w * w2 + (u1.powi(2)" "v * v2 + w * w2 + ((u1.powi(2)"
try FieldAttitude $m "&slew.date.into(), slew.frame).map(Box::new)?" "&slew.date.into(), to).map(Box::new)?"
try FieldAttitude $m "change.map_or(seen, |t| t.static_inverse().vector(seen))" "change.map_or(seen, |t| t.inverse().vector(seen).normalize())"
try FieldAttitude $m "Look::At(Direction::Velocity) => place.accelerating().velocity.unit()," "Look::At(Direction::Velocity) => FieldPlace::new(place.velocity, place.acceleration).second().unit(),"
try FieldAttitude $m "Ok(-turned.compose(from.revert(), Convention::VectorOperator)" "Ok(-from.revert().compose(turned, Convention::VectorOperator)"
m=src/attitude/free/field.rs
try FieldAttitude $m "if (x.abs() - y.abs()).value() >= 0.0 {" "if (x.abs() - y.abs()).value() < 0.0 {"
try FieldAttitude $m "let phi = dt * self.slope + (self.per_period * periods + self.integral(dt - self.period * periods));" "let phi = dt * self.slope + self.per_period * periods + self.integral(dt - self.period * periods);"
m=src/math/field_elliptic.rs
try FieldAttitude $m "if odd.value().abs() <= EPSILON { break; }" "if odd.value().abs() <= 1.0e3 * EPSILON { break; }"
try FieldAttitude $m "x * carlson(T::ONE, -T::ONE * x2 + 1.0, -self.m * x2 + 1.0)" "x * carlson(T::ONE, T::ONE - x2, T::ONE - self.m * x2)"
unset CASES
m=src/propagator/together.rs
CASES=100
try Together $m "sign * tracks[first].end.since(tracks[i].end) > 0.0" "sign * tracks[first].end.since(tracks[i].end) >= 0.0"
try Together $m "let end = step.of_numbers(inside.date, &numbers, &rates)?;" "let end = inside.clone();"
try Together $m "if i != first && !track.ended { track.next()?; }" ""
try Together $m "self.last = starts.to_vec();" "self.last = starts.iter().map(|s| State { mass: s.mass + 1.0, ..s.clone() }).collect();"
try Together $m "fn interpolated(&self) -> [bool; 2] { [self.integrated; 2] }" ""
try Together src/propagator/integrated.rs "slope[5] = orbit.angle(kind).ok()?.1;" ""
try Together src/propagator/mean.rs "fn variables(&self) -> Option<Variables> { Some(ELEMENTS) }" "fn variables(&self) -> Option<Variables> { Some(Variables::Cartesian) }"
try Together src/dsst/osculating.rs "_ if self.forward == (date >= self.from) => &self.now," "_ if !self.forward || date >= self.from || true => &self.now,"
CASES="200 9"
one 172 Together $m "step.of_numbers(inside.date," "step.of_numbers(date,"
unset CASES
# two-line elements with derivatives and their text, and all elements of orbits without derivatives
CASES=100
m=src/tle/field.rs
try FieldTle $m "T::from(PI) * Tle::turns(line2)? / 43200.0" "T::from(tle.mean_motion)"
try FieldTle $m "(self.mean_motion.square().inverse() * MU).cbrt()" "(T::from(MU) / self.mean_motion.square()).cbrt()"
try FieldTle $m "turns.value().floor()" "turns.value().trunc()"
m=src/tle/elements.rs
try FieldTle $m "c.is_ascii_uppercase() && c != b'I' && c != b'O'" "c.is_ascii_uppercase()"
try FieldTle $m "99999.99999999  +.9999999 +99999-9" "99999.99999999 0.99999999 +99999-9"
CASES="300 plain"
m=src/orbits/any.rs
try FieldOrbit $m "(values[5], rates[5]) = (angle.v, angle.d);" "(values[5], rates[5]) = given.angle(kind)?;"
try FieldOrbit $m "let w = w.normalize();" "let w = Vector3::new(w.x / w.norm(), w.y / w.norm(), w.z / w.norm());"
try FieldOrbit $m "return former.get(element); }" "}"
try FieldOrbit $m "d[3] + d[4] + self.turned(kind)?.d" "d[3] + (d[4] + self.turned(kind)?.d)"
try FieldOrbit $m "let (se, ce) = (p.dot(v) / (a * self.mu).sqrt(), share - 1.0);" "let (se, ce) = (p.dot(v) / (a.sqrt() * self.mu.sqrt()), share - 1.0);"
try FieldOrbit $m "2.0 * (y[3] * d[3] + y[4] * d[4]) / (h2.sqrt() * (1.0 + h2))" "2.0 * (y[3] * d[3] + y[4] * d[4]) / h2.sqrt() / (1.0 + h2)"
# with derivatives this comparison takes long
CASES=4
m=src/dsst/osculating.rs
try ShortPeriod $m "(1..).flat_map(|j| [format!(\"c[{j}]\"), format!(\"s[{j}]\")])" "(1..).flat_map(|j| [format!(\"s[{j}]\"), format!(\"c[{j}]\")])"
try ShortPeriod $m "format!(\"{w}[{j}][{m}]\")" "format!(\"{w}[{m}][{j}]\")"
m=src/propagation/field/dsst.rs
try ShortPeriod $m "values: y }, elements.rates, orbit.at, orbit.mu)" "values: y }, [T::ZERO; 6], orbit.at, orbit.mu)"
try ShortPeriod $m "slot.dates.iter().map(|d| d.since(at)).collect();
        let (own" "slot.dates.iter().map(|d| d.since(&at.date.into())).collect();
        let (own"
# short-period terms at other dates of each step
CASES=60
m=src/dsst/osculating.rs
try MeanElements $m "if count <= POINTS { return 0..count; }" "return 0..count.min(POINTS);"
try MeanElements $m "away(from - 1) <= away(to)" "away(from - 1) > away(to)"
try MeanElements src/dsst.rs "/ gap).ceil() as usize).max(2)" "/ gap).ceil() as usize + 1).max(2)"
CASES=4
m=src/propagation/field/ode.rs
try ShortPeriod $m "let part = (end - start) / (count as f64 - 1.0);" "let part = (end - start) / count as f64;"
# the end is exact with three dates, but not with more
try ShortPeriod $m "let t = part * i as f64 + start; (t, self.at(t))" "let t = if i + 1 == count { end } else { part * i as f64 + start }; (t, self.at(t))"
# drag and sunlight on mean elements
CASES="4 pushed"
m=src/propagation/field/dsst.rs
try ShortPeriod $m "FieldAttitude { frame, stamped: turn.at(at) }, state.mass)?;" "FieldAttitude { frame, stamped: turn.at(at) }, T::from(state.mass.value()))?;"
try ShortPeriod $m "reach.rates(x, given, mu," "reach.rates(x, [x.a, x.k, x.h, x.q, x.p, x.longitude], mu,"
try ShortPeriod $m "if let MeanForce::Drag(air) = force { new.add_averaged(air.clone()); }" "if let Some(whole) = force.whole() { new.add_averaged(whole); }"
try ShortPeriod $m "Some(Work::Push(None))," "Some(Work::Push(Some(&[(0.6, 1.0)]))),"
try ShortPeriod $m "orbit.get(Element::Longitude(Anomaly::True))?);" "x.longitude);"
m=src/dsst/surface.rs
try ShortPeriod $m "if let Self::Air = self { 6.0e-10 } else { 1.0e-15 }" "1.0e-15"
try ShortPeriod $m "|| (x.a * x.b / *radius).inverse())" "|| T::constant(*radius) / (x.a * x.b))"
try ShortPeriod $m "for (j, part) in all.chunks_mut(12).enumerate() {
                    let (sin, cos) = (l * j as f64).sin_cos();" "for (j, part) in all.chunks_mut(12).enumerate() {
                    let (sin, cos) = (l * (j + 1) as f64).sin_cos();"
unset CASES
# derivatives by finite differences or from a transition matrix
CASES="300 differences"
m=src/math/differences.rs
try FieldOrbit $m "/ (j as f64 * step)" "/ j as f64 / step"
try FieldOrbit $m "f(first + i as f64 * step)" "f(x + (i as f64 - 0.5 * (points - 1) as f64) * step)"
try FieldOrbit $m "if points < 2 { return Err(Error::new(Hipparchus::NumberTooSmallBoundExcluded, [step.into(), 1.into()])); }
        if step <= 0.0" "if points < 2 { return Err(Error::new(Hipparchus::NumberTooSmallBoundExcluded, [step.into(), 1.into()])); }
        if step == 0.0"
try FieldOrbit src/orbits/any.rs "if self.forced { Self::with_rates(variables, values, rates, self.mu)? }" "if false { *self }"
unset CASES
m=src/propagation/field/state.rs
try FieldSpacecraftState $m "FieldOrbit::with_rates(elements, o.rates, o.at, o.mu)" "FieldOrbit::new(elements, o.at, o.mu)"
try FieldSpacecraftState $m "None => fixed.attitude };" "None => FieldAttitude::aligned(tree, state.frame, &path.at(), state.frame)? };"
try Force src/forces/mod.rs "j2.at(s.date)" "j2.at(s.date.shifted(1.0e6))"
# engines from event to event with derivatives, and orbits between two others
m=src/propagation/field/forces.rs
CASES=100
# plain numbers show it as well, and sooner
export JAVA_OPTS="-Xmx2g -Dkind=plain"
try FieldNumericalPropagator $m "if !increasing { return false; }" ""
try FieldNumericalPropagator $m "change(at.date, (detector == 0) == forward)" "change(at.date, detector == 0)"
try FieldNumericalPropagator $m "from > 0.0 && if to == 0.0" "if to == 0.0"
unset JAVA_OPTS
CASES="1000 blended"
m=src/orbits/blend.rs
try FieldOrbit $m "a.scale(T::ONE - w) + b.scale(w)" "a.scale(-w + 1.0) + b.scale(w)"
try FieldOrbit $m "x * y + T::from(c)" "x * y + c"
CASES="300 plain"
try FieldOrbit src/orbits/any.rs "Ok(min(first, 2.0 * PI - first)" "Ok(min(first, down - up)"
unset CASES
# laws of attitude that follow each other at events found with derivatives
CASES=100
export JAVA_OPTS="-Xmx2g -Dkind=plain"
m=src/attitude/framed/following.rs
try FieldSwitching $m "return Ok(Action::ResetDerivatives);" "return Ok(relay.then);"
try FieldSwitching $m "if increasing { relay.increasing } else { relay.decreasing }" "relay.increasing || relay.decreasing"
try FieldSwitching $m "relay.transition.is_none().then(||" "Some(()).map(|()|"
try FieldSwitching $m "target.date.since(start.at().date) >= 0.0" "true"
m=src/attitude/framed/switching.rs
try FieldSwitching $m "start.shifted(if forward { margin } else { -margin })" "start"
try FieldSwitching $m "if let Phase::Slew(slew) = &spans[here].1 { slew.range[1] } else { start }" "start"
try FieldSwitching $m "if k > 0 && matches!(spans[k].1, Phase::Slew(_)) { spans[k - 1].0 } else { start }" "start"
try FieldSwitching src/attitude/framed/field.rs "&self.laws()[slew.laws[usize::from(slew.forward)]]" "&self.laws()[slew.laws[usize::from(self.forward)]]"
# seen with derivatives only
CASES=60
export JAVA_OPTS="-Xmx2g -Dkind=1"
try FieldSwitching src/propagation/field/ode.rs "    fn is_at(self, other: Self) -> bool { self.0.value() == other.0.value() }" ""
unset CASES JAVA_OPTS
# detectors that look again, and handlers of steps that come and go with derivatives
m=src/propagation/events.rs
try PropagatorEvent $m "let start = whole.as_ref().unwrap_or(&from);" "let start = &from;"
try PropagatorEvent $m "                    queue.clear();
" ""
CASES=60
try FieldPropagator src/propagation/field/formula.rs "    fn looks_back(&self) -> bool { true }
" ""
try FieldPropagator src/propagation/field/events.rs "Answer::LookAgain => (Action::LookAgain, None)," "Answer::LookAgain => (Action::Continue, None),"
m=src/propagation/field/steps.rs
try FieldPropagator $m "if let Some((last, _)) = &self.now { self.all[i].1.finish(last)?; }" ""
try FieldPropagator $m "if let Some((last, _)) = &self.now { for (_, h) in &mut self.all { h.finish(last)?; } }" ""
try FieldPropagator $m "if let Some(now) = &mut self.now { now.0 = step.current()?.clone(); }" ""
# the way that an ephemeris left behind still asks the law of the ephemeris, which fails far outside of its dates
CASES="19 seed=4"
try FieldPropagator src/propagation/field/formula.rs "if let Some(original) = &self.original { self.formula.answers(self.tree, &*original.law, at)?; }" ""
unset CASES
# frames that follow two-line elements at dates with derivatives
CASES="40 moving"
try FieldFrame src/frames/tree/field.rs "osculating(&model, date, T::from(tle.bstar))" "osculating(&model, date, T::ZERO)"
try FieldFrame src/frames/tree/field.rs "tree.orbit_position_at(&*tree.on_elements(tle, date)?, self.from, date, self.to)," "Ok(self.place(tree, date)?.position),"
try FieldFrame src/propagation/field/tle.rs "FieldOrbit::from_place(Variables::Cartesian, place, *at, T::from(MU))" "FieldOrbit::from_place(Variables::Cartesian, place, *at, T::from(MU * (1.0 + 1.0e-15)))"
unset CASES
# parameters whose values have derivatives
m=src/parameters/mod.rs
CASES=40
try FieldParameters $m "{ value } else { T::ZERO + most }" "{ value } else { T::from(most) }"
try FieldParameters $m "if below.value() > least || below.value().is_nan() { below }" "if below.value() >= least || below.value().is_nan() { below }"
try FieldParameters src/parameters/joined.rs "|to, from| to.reference_date.clone_from(&from.reference_date)" "|to, from| if to.reference_date.is_none() { to.reference_date.clone_from(&from.reference_date) }"
unset CASES
# what the adversarial check has found (docs/ADVERSARIAL-CHECK.md): numbers that are none, zeros of both signs, and states before an event. Its P16 shows only in minutes of FieldForceParity
# with seed=2, for which there is a unit test, and its P3 only with -Dorekit.odd=true, with which TroposphereParity also has a known difference
CASES=20000
try Hostile src/propagation/gravity.rs "[&mut self.p0, &mut self.p1, &mut self.p2, &mut self.d] { v.fill" "[&mut self.p1, &mut self.p2] { v.fill"
try Hostile src/orbits.rs "if m2 == 0.0 { return Err(Hipparchus::ZeroNorm.into()); }" ""
try Hostile src/orbits/circular.rs 'if !(a > 0.0) { return Err(not_closed("CircularOrbit")); }' 'if a <= 0.0 { return Err(not_closed("CircularOrbit")); }'
try Hostile src/time/scales.rs "if !self.ordered || date.0.is_nan() {" "if !self.ordered {"
try Hostile src/gnss/observation.rs "if self.header.interval < 0.0 {" "if false {"
try RelativeMotion src/relative/mod.rs "if from == to { return Ok(s); }" ""
try RelativeMotion src/relative/paths.rs "self.points)?;
        positive(" ""
unset CASES
try MeanEvents src/dsst.rs ".showing(wanted, &shown)" ""
try Units src/units.rs 'if self.depth == DEEPEST { return Err(Error::refused("more than 1000 parentheses within each other")); }' ""
try Control src/propagation/free.rs "FieldRotation([q0, q1, q2, q3].map(Gradient::constant)).apply(Triple::from(change.acceleration))" "Triple::from(Rotation { q0, q1, q2, q3 }.apply(change.acceleration))"
try Calendar src/time/offset.rs "|| power.len() > 10 {" "|| power.len() > 10 || whole.is_empty() && part.is_empty() {"
try DelayPartials src/troposphere/source.rs "h * G::constant(dry)" "h * dry"
try DamagedFiles src/gnss/antenna.rs "!last(s.from) && " ""
# what docs/CORRECTNESS-REVIEW.md has found: the weather of laser ranging depends on the date asked for before
try CrdHistory src/crd.rs "date.since(self.records[i].date) <= 0.0)" "date.since(self.records[i].date) < 0.0)"
# a new state for a part of a propagation that got another law
CASES=40
try FieldGnssPropagator src/propagation/field/formula.rs "Arc::clone(&self.original.as_deref().unwrap_or(&self.common).law)" "Arc::clone(&self.common.law)"
CASES=30000
JAVA_OPTS="-Xmx2g -Dorekit.odd=true" try Lambert src/lambert.rs "crate::math::fast::min((tau / PI).floor(), i32::MAX as f64)" "(tau / PI).floor().min(i32::MAX as f64)"
CASES="4000 45 NUMERICAL"
# a kept orbit of a kept orbit with another law, where the former law ends
one 1524 Propagator src/propagator/formula.rs "if F::TURNS {" "if false {"
CASES="60000 51 STORED"
# the same for a table with a law
one 13704 Propagator src/propagator/kept.rs "    type Memory = ();
    const ANEW: bool = true;
    const TURNS: bool = true;" "    type Memory = ();
    const ANEW: bool = true;"
CASES="1500 42 KEPLER"
# an impulse along axes that an orbit exactly above the equator does not have
one 959 PropagatorMatrices src/events/flying.rs "if !attitude.is_defined(p, v) { return Err(crate::attitude::no_axes()); }" ""
CASES="8000 61 NUMERICAL"
# the velocity from a kept orbit so far outside of it that the elements give no acceleration
one 1248 Propagator src/propagator/formula.rs "        there.motion()?;" ""
CASES="64 0 NUMERICAL"
# a propagator from a builder that starts above a pole
one 49 PropagatorBuilder src/builders/named.rs "    fn first_matrix(&self, from: &State, first: &Matrix6) -> Result<Matrix6, Error> { Numerical::first_matrix_of(self.variables, from, first) }
    fn first_column(&self, from: &State, first: &[f64; 6]) -> Result<[f64; 6], Error> { Numerical::first_column_of(self.variables, from, first) }
    fn first(&self, from: &State) -> Result<Path, Error> { Numerical::first_of((self.variables, self.forces.forces().mu), from) }" ""
CASES="1200 seed=14"
# a satellite of the block IIR that moves along its position, which has no angle from the Sun
try AttitudeFrames src/gnss/attitude.rs "if sun.norm() * momentum.norm() == 0.0 { return Err(Hipparchus::ZeroNorm.into()); }" ""
CASES=30
# a letter at the end of a number that Java reads with a Scanner
try GnssFiles src/gnss/clock.rs 'scanned(words.next().or_else(|| how.fail_unchecked("a date that is not complete"))?)?' 'number(words.next().or_else(|| how.fail_unchecked("a date that is not complete"))?)?'
# the errors with Orekit's messages: their texts, and which one comes where something is refused
CASES=5
# texts of messages in all languages
try Errors src/errors/format.rs "quoted = !quoted; }," "quoted = false; },"
try Errors src/errors/format.rs "None => { text.push('{'); text.push_str(number.trim()); text.push('}'); }" "None => {}"
try Errors src/errors/format.rs "(up || kept % 2 == 1)" "up"
try Errors src/errors/format.rs "if x < 32.0 * TWO_TO_53 { 1 }" "if x < 64.0 * TWO_TO_53 { 1 }"
try Errors src/errors/format.rs "x.is_sign_negative(), &digits" "x < 0.0, &digits"
try Errors src/errors/format.rs "(point - 1 - i) % 3 == 0" "(point - i) % 3 == 0"
try Errors src/errors/format.rs 'format!("{}\u{221e}", signs.minus)' '"-\u{221e}".to_string()'
try Errors src/errors/format.rs '.text() + " TAI"' '.text() + " UTC"'
try Errors src/errors/language.rs "Self::French => ('\u{202f}', ',')" "Self::French => ('\u{a0}', ',')"
try Errors src/errors/language.rs "if self == Self::Greek { 'e' }" "if self == Self::Danish { 'e' }"
try Errors src/errors/language.rs "Message::Hipparchus(_) if self == Self::French" "Message::Hipparchus(_) if self == Self::Italian"
try Errors src/errors/language.rs '!text.to_lowercase().contains("missing translation")' '!text.contains("missing translation")'
CASES=8000
# a clock made of others at a date that is no number
CASES= one 9217 NamedMeasurement src/clocks.rs "            Self::Aggregated(_) if at.date.0.is_nan() => Err(given_up(at.date)),
" ""
# which error comes, and with what
try Refusals src/tle/elements.rs "[i.into(), sum.into(), last.into(), line.into()]" "[i.into(), last.into(), sum.into(), line.into()]"
try Refusals src/tle/generation.rs "[self.satellite.into(), name.into(), text.into()]" "[self.satellite.into(), text.into(), name.into()]"
try Refusals src/events/measures.rs "[*one, *other, *azimuth]" "[*other, *one, *azimuth]"
try Refusals src/events/mod.rs "[date.into(), low.into(), high.into(), gap.into()" "[date.into(), high.into(), low.into(), gap.into()"
try Refusals src/events/mod.rs "if dates.contains(&d) { continue; }" ""
try Refusals src/events/ellipse.rs "if center.cross(meridian).norm() == 0.0 { return Err(Hipparchus::CannotNormalizeAZeroNormVector.into()); }" "if center.cross(meridian).norm() == 0.0 { return Err(Hipparchus::ZeroNorm.into()); }"
try Refusals src/orbits/orbit.rs "d: self.rates[5] }, kind)?" "d: mean_motion(values[0], self.mu) }, kind)?"
try Refusals src/orbits/smooth.rs "const STEPS: [usize; 2] = [50, 1_000_000];" "const STEPS: [usize; 2] = [51, 1_000_000];"
# the errors of propagators, attitudes, interpolation and tables
CASES=
try Interpolation src/interpolation.rs "return Err(too_few(n, self.points));" "return Err(too_few(self.points, n));"
try Interpolation src/interpolation.rs "return Err(beyond(date, first, last));" "return Err(beyond(date, last, first));"
try Aim src/control/aim.rs "if v.norm() == 0.0 { Err(Hipparchus::CannotNormalizeAZeroNormVector.into()) }" "if v.norm() == 0.0 { Err(Hipparchus::ZeroNorm.into()) }"
try Refusals src/stored.rs "[n.into(), many.into()]" "[many.into(), n.into()]"
try Refusals src/stored.rs "if parts.is_empty() { Err(Orekit::NotEnoughPropagators.into()) }" "if parts.is_empty() { Err(Orekit::NotEnoughAttitudeProviders.into()) }"
try Aim src/control/aim.rs "self.mu.ok_or_else(|| Orekit::UndefinedOrbit.into())" "self.mu.ok_or_else(|| Orekit::UndefinedAbsolutePvcoordinates.into())"
try Attitude src/attitude/sequence.rs "[window.into(), threshold.into()]" "[(window * 2.0).into(), threshold.into()]"
try Refusals src/attitude/table.rs "[rows.len().into(), samples.into()]" "[samples.into(), rows.len().into()]"
try PropagatorEquations src/propagator/integrated.rs "if from.mass <= 0.0 { return Err(Error::new(Orekit::NotPositiveSpacecraftMass, [from.mass.into()])); }" "if from.mass <= 0.0 { return Err(Error::new(Orekit::NotPositiveSpacecraftMass, [(-from.mass).into()])); }"
try Propagator src/propagator/formula.rs "return Err(Orekit::CannotStartPropagationFromInfinity.into());" "return Err(Orekit::InitialStateNotSpecifiedForOrbitPropagation.into());"
try Refusals src/propagation/field/zonal.rs "[name.into(), (tries + 1).into()]" "[name.into(), tries.into()]"
try Refusals src/propagation/field/eckstein_hechler.rs "Orekit::AlmostEquatorialOrbit, [i.value().to_degrees().into()]" "Orekit::AlmostEquatorialOrbit, [i.value().into()]"
try Refusals src/propagation/field/state.rs "[date.into(), turned.into()]" "[turned.into(), date.into()]"
try FreeMotion src/propagation/free.rs "Error::new(Orekit::InertialForceModelMissing, [tree.name(places.frame()).into()])" "unsuitable(tree.name(places.frame()).to_string())"
# values that are not kept any more, an unknown proxy, and which of several errors of a propagation comes
CASES=
try Refusals src/time/timeline.rs "Error::new(Orekit::ExpungedSpan, [date.into()])" "Error::new(Orekit::ExpungedSpan, [date.shifted(1.0).into()])"
try Refusals src/time/timeline.rs "{ Err(given_up(date)) } else { Ok(self.get(date)) }" "{ Err(Orekit::NoCachedEntries.into()) } else { Ok(self.get(date)) }"
try Ntrip src/gnss/ntrip/http.rs "Error::new(Orekit::UnknownHost, [host.as_str().into()])" "Error::new(Orekit::UnknownHost, [self.host.as_str().into()])"
CASES="3000 0 ECKSTEIN"
try PropagatorData src/analytical/flight.rs "let c = circular(orbit)?;
                above(orbit.semi_major_axis(), field.radius)?;" "above(orbit.semi_major_axis(), field.radius)?;
                let c = circular(orbit)?;"
CASES="3000 0 KEPLER"
try PropagatorData src/propagator/formula.rs "if let Err(lost) = &gone && lost.is_root() { return Err(lost.error()); }" ""
CASES="3000 0 TLE"
try PropagatorData src/propagator/formula.rs "if self.is_lost() { return None; }" "if self.failed.is_some() { return None; }"
CASES="300 0 NUMERICAL"
try PropagatorData src/propagator/common.rs "if self.provided.is_empty() { Orekit::InitialStateNotSpecified" "if true { Orekit::InitialStateNotSpecified"
CASES=
# regions of the sphere, mean elements that are lost, lines, the ends of an ephemeris, two-line elements, and the order of what the air misses
CASES=
try FieldOfView src/math/sphere.rs "Unresolved::Open => Hipparchus::OutlineBoundaryLoopOpen.into()" "Unresolved::Open => Hipparchus::ZeroNorm.into()"
try FieldOfView src/math/sphere.rs "[tolerance.into(), \"Sphere2D.SMALLEST_TOLERANCE\".into(), SMALLEST_TOLERANCE.into()]" "[SMALLEST_TOLERANCE.into(), \"Sphere2D.SMALLEST_TOLERANCE\".into(), tolerance.into()]"
try Aim src/dsst.rs "if e2.is_nan() { no_argument(Origin::Longitude) } else { crate::orbits::not_closed(class) }" "crate::orbits::not_closed(class)"
try Refusals src/math/line.rs "Err(Hipparchus::ZeroNorm)" "Err(Hipparchus::ConvergenceFailed)"
try Refusals src/bodies.rs "Epoch(reading - if self.tcb { Scale::Tcb } else { Scale::Tdb }.offset_from_tai(start))" "start"
try Refusals src/bodies.rs "[tracks().find(|t| t.starts[0].0 == first)?.before(date.shifted(NEAR)).into()]" "[date.into()]"
try Refusals src/atmosphere/mod.rs "if sun.x.is_nan() { f64::NAN } else { harris_priester::density(ellipsoid, *exponent, sun, p) }" "harris_priester::density(ellipsoid, *exponent, sun, p)"
try Refusals src/atmosphere/mod.rs "first.or_else(|| sun(ephemeris)).or_else(|| low(altitude(), 90000.0)).or(last)" "first.or(last).or_else(|| sun(ephemeris)).or_else(|| low(altitude(), 90000.0))"
try Refusals src/tle/generation.rs "if self.satellite >= 340_000" "if self.satellite > 340_000"
try Refusals src/tle/elements.rs "Date::from_day_of_year(year, day)?" "Date::from_j2000_day(Date { year: year - 1, month: 12, day: 31 }.j2000_day() + day)"
try Conversion src/analytical/partials/mod.rs "if a.value() > 0.0 { (es * es + ec * ec).sqrt() } else { (-(m2 / (a * mu))).plus(1.0).sqrt() }" "(es * es + ec * ec).sqrt()"
# why mean elements have no rates, the order in which damaged files fail, and that of the Moon and the barycenter
CASES=
try MeanEvents src/dsst.rs "if let Err(why) = x.closed() { return Some(why); }" ""
try MeanEvents src/dsst/surface.rs "lost.get_or_insert(elements);" "lost = Some(elements);"
try MeanEvents src/dsst.rs "self.why.take().map_or(said, Failure::Because)" "said"
try MeanEvents src/dsst/course.rs "self.motion.look(date, &first(y), &rates);" ""
try DamagedFiles src/gnss/hatanaka.rs "|| self.given > 0 && self.given < self.current.len() { self.uncompress(how)?; }" "|| self.given < self.current.len() { self.uncompress(how)?; }"
try DamagedFiles src/gnss/antenna.rs "if !self.counted { return Err(Error::unchecked(\"an antenna without frequencies\")); }" ""
try DamagedFiles src/ionosphere/ionex.rs "how.error(i + 1, whole)" "how.error(i + 1, line)"
try DamagedFiles src/orbex.rs "[second.into(), 0.into(), 86401.into()]" "[second.into(), 0.into(), 86400.into()]"
CASES="300 0 INTEGRATED_GLONASS" one 99 PropagatorMatrices src/propagator/kept.rs "near).ok_or_else(|| no_numbers(&self.names[0].0))" "near).ok_or_else(|| never_there(state.date))"
CASES="400 0 NUMERICAL" one 254 PropagatorBuilder src/propagation/mod.rs "self.lost() || outcome.is_err() && self.reason.is_some()" "self.lost()"
CASES= one 146 ParametersEstimation src/atmosphere/mod.rs "if p.x.is_nan() { anywhere } else { p }, spin, seasons).is_err()" "if p.x.is_nan() { anywhere } else { p }, spin, seasons).map_or(true, f64::is_nan)"
CASES="40 zonal 6" try MeanBatch src/dsst/follow.rs "if state[1] * state[1] + state[2] * state[2] >= 1.0 { return" "if false { return"
CASES="240 MEAN_ELEMENTS" one 200 ForceFit src/propagation/faults.rs "let lost = p.x.is_nan();" "let lost = p.x.is_nan() || v.x.is_nan();"
CASES=400 one 243 FreeEvent src/propagation/faults.rs "force.dark(&satellite, ground.spin.rotation).or_else(|| force.fails(&satellite, &ground, &mut work.seasons).then(|| Hipparchus::CannotNormalizeAZeroNormVector" "force.dark(&satellite, ground.spin.rotation).or_else(|| force.fails(&satellite, &ground, &mut work.seasons).then(|| Hipparchus::ZeroNorm"
CASES=120 one 82 FreeForce src/propagation/sunlight.rs "(!satellite.x.is_nan()).then(|| Hipparchus::ZeroNorm.into())" "Some(Orekit::PointInsideEllipsoid.into())"
CASES= one 961 FreeForce src/forces/light.rs "if both.earth.value().is_nan() { return Err(j); }" ""
CASES= one 3578 FreeForce src/forces/mod.rs "=> !s.p.x.is_nan() && law.has_no_axes(s.turned(law, ground.spin.rotation))," "=> false,"
CASES= one 577 FreePartials src/propagation/free.rs "if motion.gave_up(&Err::<(), _>(Failure::NoDerivatives)) { return motion.why(); }" ""
CASES= one 28 FreePartials src/propagation/faults.rs "force.dark_varied(&Satellite { date, p, v, mass: y[6], attitude: Rotation::IDENTITY, seen: self.seen.as_ref() }, earth)" "None"
CASES= try FlightMatrices src/analytical/flight.rs "self.unplaced = if orbit.position.x.is_nan() { orbit.converges().err() } else { None };" ""
CASES= one 1493 FreePartials src/events/varied.rs "let Self::Eclipse { by, body, .. } = self else { return None };" "let Self::Eclipse { by, body, .. } = self else { return None }; if !body.radius.is_nan() { return None; }"
CASES=500 try DamagedFiles src/gnss/rinex.rs "Err(why) => self.how.later(why) }" "Err(why) => return self.how.fail(why) }"
CASES=3000 try DamagedFiles src/gnss/mod.rs "        Keplerian::new(elements, Anomaly::Mean).check()?;" ""
CASES=3000 try DamagedFiles src/gnss/rinex.rs "    Some(GnssDate::new(week, seconds, calendar, rollover).unwrap_or_else(|why| { how.later(why); GnssDate::NONE }))" "    how.part(GnssDate::new(week, seconds, calendar, rollover))"
CASES=3000 try DamagedFiles src/gnss/almanac.rs "Err(why) if why.is_orekit() => return Err(why)," "Err(why) if true => return Err(why),"
CASES= try Almanac src/dsst.rs "self.forces.zonal.is_some() || self.forces.tesseral.is_some() || self.j2" "self.zonal.is_some() || self.tesseral.is_some() || self.j2"
CASES= try AttitudeFlights src/propagation/mod.rs "if !known && let Ok(y) = self.variables" "if false && let Ok(y) = self.variables"
CASES= try AttitudeFlights src/propagation/mod.rs "if let Some(Some(Err(why))) = lost { self.reason.get_or_insert(why); }" ""
try AttitudeFrames src/propagation/ode.rs "if next.is_nan() { return Err(Failure::NotANumber(f64::NAN)); }" "if next.is_nan() { return Err(Failure::NotANumber(0.0)); }"
try Integrator src/propagation/mod.rs "(Failure::Singular | Failure::NoForce, Err(Failure::NotANumber(t))) => Failure::NotANumber(*t), " ""
try Integrator src/propagation/ode/methods.rs "if let Failure::NotANumber(_) = why { Failure::NotANumber(t) } else { why }" "{ let _ = t; why }"
CASES= try AttitudeFrames src/frames/tree/moving.rs "self.full(tree, date).turn.rotation.q0.is_nan().then(" "tree.transform::<StaticTransform>(self.parent, self.axes, date).rotation.q0.is_nan().then("
CASES= try AttitudeFlights src/attitude/guidance.rs "[\"Duration::Asked\".into()]" "[\"Asked\".into()]"
CASES= try AttitudeFlights src/attitude/guidance.rs "if duration > 0.0 && duration.is_finite()" "if duration.is_finite()"
CASES="3000 0 NUMERICAL" one 26 PropagatorEquations src/propagation/mod.rs "            if self.reason.is_none() { self.reason = why; }" "            let _ = why;"
CASES="300 0 ECKSTEIN" try PropagatorMatrices src/analytical/eckstein_hechler.rs "AlmostEquatorialOrbit, [mean.i.to_degrees().into()]" "AlmostEquatorialOrbit, [mean.i.into()]"
try Refusals src/bodies.rs "Body::EarthMoon => &[Body::Moon, Body::EarthMoon]" "Body::EarthMoon => &[Body::EarthMoon, Body::Moon]"
# errors of messages by the CCSDS and of units
CASES=
try Ccsds src/ccsds/token.rs 'Error::new(Orekit::UnableToParseElementInFile, [self.name.into(), self.line.into(), Part::File])' 'Error::new(Orekit::UnableToParseElementInFile, [self.content.into(), self.line.into(), Part::File])'
try Ccsds src/ccsds/token.rs 'if value.is_some() && self.version < since {' 'if value.is_some() && self.version <= since {'
try Ccsds src/ccsds/block.rs 'Error::new(Orekit::CcsdsTimeSystemNotReadYet, [t.line.into(), Part::File])' 'Error::new(Orekit::CcsdsTimeSystemNotReadYet, [(t.line + 1).into(), Part::File])'
try Ccsds src/ccsds/block.rs '[uppercase(content).into(), t.line.into(), Part::File]' '[uppercase(content).into(), (t.line + 1).into(), Part::File]'
try Ccsds src/ccsds/aem.rs '[Some((false, _)), Some((false, b))] => return Err(Error::new(Orekit::CcsdsInvalidFrame, [b.name' '[Some((false, b)), Some((false, _))] => return Err(Error::new(Orekit::CcsdsInvalidFrame, [b.name'
try Ccsds src/ccsds/acm.rs 'Err(Error::new(Orekit::InconsistentNumberOfElements, [e.into(), n.into()]))' 'Err(Error::new(Orekit::InconsistentNumberOfElements, [n.into(), e.into()]))'
try Ccsds src/ccsds/ocm.rs 'Error::new(Orekit::WrongNbComponents, [description(kind).into(), usual.len().into(), given.len().into()])' 'Error::new(Orekit::WrongNbComponents, [kind.into(), usual.len().into(), given.len().into()])'
try Ccsds src/ccsds/ocm.rs 'if any_trajectory && mu.is_nan() &&' 'if mu.is_nan() &&'
try Ccsds src/ccsds/write.rs 'Error::new(Orekit::CcsdsMissingKeyword, [key.into(), Part::File])' 'Error::new(Orekit::UninitializedValueForKey, [key.into()])'
try EphemerisFile src/ephemeris/oem.rs 'Error::new(Orekit::CcsdsInconsistentTimeSystems, [first.into(), other.into()])' 'Error::new(Orekit::CcsdsInconsistentTimeSystems, [other.into(), first.into()])'
try Units src/units.rs 'Error::new(Orekit::IncompatibleUnits, [one.into(), other.into()])' 'Error::new(Orekit::IncompatibleUnits, [other.into(), one.into()])'
try Units src/units.rs 'Error::new(message, [a.into(), b.into()])' 'Error::new(message, [b.into(), a.into()])'
try MessageStream src/ccsds/stream.rs '[span.start.into(), span.stop.into(), span.start.since(span.stop).into()]' '[span.start.into(), span.stop.into(), span.stop.since(span.start).into()]'
try CcsdsFrames src/ccsds/frames.rs 'let center = center.ok_or_else(|| no_center("No Orbit center name"))?;' 'let center = center.ok_or_else(|| invalid("No reference frame"))?;'
try Refusals src/ccsds/frames.rs 'Error::new(Orekit::UnsupportedTransform, [name.name.as_str().into(), tree.name(pivot).into()])' 'Error::new(Orekit::UnsupportedTransform, [tree.name(pivot).into(), name.name.as_str().into()])'
try OcmStates src/ccsds/ocm_states.rs 'if !all.is_empty() { self.frames(names, tree, all.start)?; }' ''
# errors of data, time, frames, bodies and models of the Earth
CASES=
try Refusals src/clocks.rs 'Error::new(Orekit::NotEnoughData, [0.into()])' 'Error::new(Orekit::NotEnoughData, [1.into()])'
try Refusals src/clocks/named.rs '[all[id].name.as_str().into(), wanted.into()]' '[wanted.into(), all[id].name.as_str().into()]'
try Refusals src/ellipsoid/lines.rs '[low, high, first, last].map(Part::from)' '[low, high, last, first].map(Part::from)'
try Refusals src/ellipsoid/triaxial.rs 'return Err(Hipparchus::ZeroNorm.into());' 'return Err(Hipparchus::CannotNormalizeAZeroNormVector.into());'
try Refusals src/atmosphere/mod.rs '.or_else(|| sun(ephemeris)).or_else(|| low(altitude(), 120000.0)),' '.or_else(|| low(altitude(), 120000.0)).or_else(|| sun(ephemeris)),'
try Refusals src/atmosphere/mod.rs '[date.into(), first.into(), last.into()]) } else { error }' '[date.into(), last.into(), first.into()]) } else { error }'
try Refusals src/bodies.rs 'const NEAR: f64 = 50.0 * 86400.0;' 'const NEAR: f64 = 30.0 * 86400.0;'
try Refusals src/magnetic.rs 'year.into(), model.from.into(), model.to.into()]' 'year.into(), model.to.into(), model.from.into()]'
try TimeFiles src/time/leaps.rs '[Of::File, year.into(), month.into(), date.day.into(), day.into()]' '[Of::File, year.into(), month.into(), day.into(), date.day.into()]'
try TimeFiles src/time/leaps.rs '[end.into(), Of::File, line.into()]' '[(end + 1).into(), Of::File, line.into()]'
try EopFiles src/frames/eop_files.rs 'let wrong = || Error::new(Orekit::UnexpectedDataAtLineInFile, [n.into(), Of::File]);' 'let wrong = || Error::new(Orekit::UnexpectedDataAtLineInFile, [(n + 1).into(), Of::File]);'
try DataSet src/propagation/icgem.rs 'Orekit::MissingGravityFieldCoefficientInFile, ["C".into(), n.into(), m.into(), Of::File]' 'Orekit::MissingGravityFieldCoefficientInFile, ["C".into(), m.into(), n.into(), Of::File]'
try Calendar src/time/calendar.rs 'Error::new(Orekit::NonExistentWeekDate, [year, week, day]' 'Error::new(Orekit::NonExistentWeekDate, [year, day, week]'
try Calendar src/time/codes.rs '[time.len().into(), length.into()]' '[length.into(), time.len().into()]'
try Tessellation src/tessellation/mesh.rs '[g.latitude, g.longitude].map(|a| to_degrees(a).into())' '[g.latitude, g.longitude].map(|a| a.into())'
# errors of files and messages of navigation satellites
CASES=
# the line of a wrong number of columns is that of the next line
try GnssFiles src/gnss/antenna.rs 'Error::new(Orekit::WrongColumnsNumber, [Part::File, self.line.into(),' 'Error::new(Orekit::WrongColumnsNumber, [Part::File, (self.line + 1).into(),'
# the two frequencies that do not fit are exchanged
try GnssFiles src/gnss/antenna.rs 'started.unwrap_or("null").into(), row.words(3, 3).into()]' 'row.words(3, 3).into(), started.unwrap_or("null").into()]'
# another message for a station without data at a date
try GnssFiles src/gnss/sinex.rs 'Error::new(Orekit::MissingStationDataForEpoch, [date.into()])' 'Error::new(Orekit::NoCachedEntries, [date.into()])'
# the satellites that are allowed and those found are exchanged
try GnssFiles src/gnss/observation.rs '[self.line.into(), Part::File, n.into(), most.into()]' '[self.line.into(), Part::File, most.into(), n.into()]'
# a navigation file is refused for its kind before its version
try Gnss src/gnss/rinex.rs 'return self.how.fail(Error::new(Orekit::WrongParsingType, [Part::File]));' 'return self.how.fail(Error::new(Orekit::UnsupportedFileFormatVersion, [Part::File]));'
# the message of a file that ends within its compressed text
try GnssFiles src/gnss/hatanaka.rs 'how.fail(Error::new(Orekit::UnexpectedEndOfFile, [Part::File]))' 'how.fail(Error::new(Orekit::UnableToParseLineInFile, [Part::File]))'
# the room for a field is one place too large in the message
try RinexWriter src/gnss/writer.rs '[field.to_string().into(), room.into()]' '[field.to_string().into(), (room + 1).into()]'
# the message names one satellite more than the version of SP3 allows
try Sp3 src/sp3.rs '[h.version.into(), most.into(), found.into(), Part::File]' '[h.version.into(), (most + 1).into(), found.into(), Part::File]'
try Sp3 src/sp3.rs '.map(|s| &s.id).collect::<std::collections::BTreeSet<_>>().len() }' '.count() }'
try Sp3 src/sp3/write.rs 'position(|first| first.id == s.id)' 'rposition(|first| first.id == s.id)'
try Sp3 src/sp3/write.rs '1.0e-3), 2.0, 1.0e-3), 3)' '1.0e-3), 2.0, 1.0e-3), 3).or_else(|_| fitting(0, 3))'
try Sp3 src/sp3/write.rs '.filter(|s| names.insert(&s.id))' '.filter(|s| names.insert(&s.id) || true)'
try Sp3 src/sp3.rs 'let known = file.different();' 'let known = file.satellites.len();'
try Hostile src/orbits.rs 'let truth = self.angle(Anomaly::True);
            if 1.0' 'let truth = if e == 1.0 && self.kind != Anomaly::True { PI.copysign(self.anomaly) } else { self.angle(Anomaly::True) };
            if 1.0'
try Integrator src/propagation/ode.rs '[n.into(), 2.into()]' '[2.into(), n.into()]'
# columns of ORBEX are counted from 0
try Orbex src/orbex.rs '[line, Part::File, count.into(), (*kind).into()]' '[line, Part::File, (count - 1).into(), (*kind).into()]'
# a date after the end of an ephemeris is called one before its start
try EphemerisFile src/ephemeris/mod.rs 'Error::new(Orekit::UnableToGenerateNewDataAfter, [last.into(),' 'Error::new(Orekit::UnableToGenerateNewDataBefore, [last.into(),'
# the vector before is counted from 1
try EphemerisFile src/ephemeris/iirv.rs '[i.into(), vectors[i].sequence.into(), vectors[i + 1].sequence.into()]' '[(i + 1).into(), vectors[i].sequence.into(), vectors[i + 1].sequence.into()]'
# seconds of a day up to 86400 only
try Crd src/crd.rs 'Error::new(Orekit::OutOfRangeSecondsNumberDetail, [t.to_f64().into(), 0.into(), 86401.into()])' 'Error::new(Orekit::OutOfRangeSecondsNumberDetail, [t.to_f64().into(), 0.into(), 86400.into()])'
# the kind of a DAF file is looked at after its transfer string
try Daf src/daf.rs 'if !is_kind(&kind) { return' 'if !is_kind(&kind) && head[CHECK_AT..CHECK_AT + TRANSFER_CHECK.len()] == *TRANSFER_CHECK { return'
# the word with a wrong parity is counted from 0
try GpsSubFrame src/gnss/subframe.rs '[(i + 1).into()]' '[i.into()]'
# the lines of a source table are counted one too far
try Ntrip src/gnss/ntrip/table.rs '[caster.into(), n.into(), line.into()]' '[caster.into(), (n + 1).into(), line.into()]'
# errors of orbit determination, encounters, covariances, conversion, relative motion and control
unset CASES
# the time by which the dates are in the wrong order has the other sign
try InitialOrbit src/estimation/initial.rs '[dates[0].into(), dates[1].into(), (-dt).into()]' '[dates[0].into(), dates[1].into(), dt.into()]'
# the last two differences of three dates are exchanged
try InitialOrbit src/estimation/initial.rs 'c.since(a).into(), c.since(b).into()]' 'c.since(b).into(), c.since(a).into()]'
# the largest number of revolutions is named first
try Lambert src/lambert.rs '[revolutions.into(), self.max_revolutions.into()]' '[self.max_revolutions.into(), revolutions.into()]'
# the two distances of a turn are exchanged
try Refusals src/relative/paths.rs '[self.turn.into(), self.maneuver.' '[self.maneuver.into(), self.turn.'
# another message for a frame that needs the forces of inertia
try Control src/control/equations.rs 'Error::new(Orekit::NonPseudoInertialFrameNotSuitableAsReferenceForInertialForces, [tree.name(from).into()])' 'Error::new(Orekit::InertialForceModelMissing, [tree.name(from).into()])'
# the limit of the calls is one too large
try Refusals src/collision/field.rs 'Error::new(Hipparchus::MaxCountExceeded, [self.max.into()])' 'Error::new(Hipparchus::MaxCountExceeded, [(self.max + 1).into()])'
# the rows of a matrix that is not symmetric are counted from 1
try Estimation src/estimation/batch.rs 'Error::new(Hipparchus::NonSymmetricMatrix, [i.into(), j.into()' 'Error::new(Hipparchus::NonSymmetricMatrix, [(i + 1).into(), j.into()'
# the two sizes are exchanged
try MeanEstimation src/estimation/mean.rs '[6_i32.into(), self.point.len().into()]' '[self.point.len().into(), 6_i32.into()]'
# the kinds of orbit are exchanged
try Refusals src/covariance/frames.rs '[variables.name().into(), Variables::Cartesian.name().into()]' '[Variables::Cartesian.name().into(), variables.name().into()]'
# the names of the parameters that there are stand without spaces
try Conversion src/conversion/parameters.rs '[name.into(), known.join(", ").into()]' '[name.into(), known.join(",").into()]'
# the missing argument of a circular orbit is called one of an equinoctial orbit
try Force src/forces/small.rs 'Variables::Circular(_) => Err(no_argument(Origin::Latitude))' 'Variables::Circular(_) => Err(no_argument(Origin::Longitude))'
# satellites and planes are exchanged
try Walker src/orbits/walker.rs '[planes.into(), total.into()]' '[total.into(), planes.into()]'
# another word of the name of a clock's term
try NamedMeasurement src/clocks/named.rs '[name.as_str().into()]' '[name.to_uppercase().into()]'
# the samples asked for are told instead of those that there are
try Stored src/covariance/interpolation.rs 'Error::new(Orekit::NotEnoughData, [dates.len().into()])' 'Error::new(Orekit::NotEnoughData, [self.nodes.points.into()])'
# a hyperbola without an anomaly has no message
try Escort src/events/live.rs '|k| k.e > 1.0) => Err(no_hyperbola())' '|k| k.e > 1.0) => Err(Error::unchecked("no hyperbola"))'
unset CASES
exit $missed
