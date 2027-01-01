# Small errors that the recorded comparisons do not notice

Comparisons with Java were to notice each of them. By comparison, with the file in `src` (or in `tests/replay/calls`) and the beginning of the text that is replaced; `tools/small-errors.jsonl` has the whole texts. See `PURE-RUST.md`.

## Aim: 1

- `events/flying.rs`: `in_teme: view.own == Frame::Teme`

## AirDensity: 2

- `atmosphere/jacchia_bowman.rs`: `if km <= 105.0 { ln[5] = ln[4] - 25.0; }`
- `atmosphere/weather.rs`: `+ (utc.offset_from_tai(date) - utc.offset_from_tai(day.date))`

## AllParameters: 12

- `tests/replay/calls/forces.rs`: `self.more(ctx)?.by_name()`
- `forces/mod.rs`: `Self { named: true, ..self }`
- `propagation/mod.rs`: `(work.turning || more.named)`
- `parameters/shared.rs`: `self.joined = Some((all, list));`
- `events/driven.rs`: `Start => [(Median, 0.5 * delta), (Duration, -delta)]`
- `events/driven.rs`: `Stop => [(Median, 0.5 * delta), (Duration, delta)]`
- `propagation/mod.rs`: `self.central.relativity.unwrap_or(self.mu)`
- `propagation/partials/mod.rs`: `(flows || forces.more`
- `estimation/timings.rs`: `b.driven.select(limit, true);`
- `estimation/timings.rs`: `named.join();`
- `estimation.rs`: `known.or_else(|| timings::guess(self.forces, burner, limit))`
- `estimation/filter.rs`: `state[c] = again(state[c], i);`

## Analytical: 6

- `analytical/dual.rs`: `* (inv * inv) }`
- `analytical/eckstein_hechler.rs`: `if shift.abs() <= 1.0e-11 { return Ok(x); }`
- `analytical/brouwer_lyddane.rs`: `(5.0 - 3.0 * n2) * (3.0 - 7.0 * ci2)`
- `analytical/brouwer_lyddane.rs`: `term *= square * (1.0 / (d * (d + 1.0)));`
- `analytical/eckstein_hechler.rs`: `- 175.0 * q * g6 * s2 * (1.0`
- `analytical/eckstein_hechler.rs`: `qe * 21.0 / 80.0 * s4`

## Atmosphere: 1

- `atmosphere/weather.rs`: `("BEGIN MONTHLY_FIT", &mut *predicted)`

## Attitude: 1

- `attitude/sequence.rs`: `!(1..=3).contains(&s.conditions)`

## AttitudeFlights: 18

- `attitude/guidance.rs`: `Phase::Turn(_) => Some(self.motion(date, course, world)?.rotation),`
- `propagation/mod.rs`: `Some(a) => self.met = a.rotation, None`
- `propagation/mod.rs`: `if self.forces.maneuvers.is_some_and(|m| m.is_found(event)) { return true; }`
- `propagation/mod.rs`: `(found..events + usize::from(listens))`
- `propagation/mod.rs`: `(more.burns() || self.remembers())`
- `attitude/guidance.rs`: `sky.as_ref().is_some_and(|s| s.0.tree.remembers()) ||`
- `frames/interpolated.rs`: `// there are no samples up to such a date if !date.is_finite() { return FullTransform::UNDEFINED; }`
- `propagation/free.rs`: `if let Ok(o) = &outcome { motion.tell_end(end, o).ok_or(Failure::Singular)?; }`
- `propagation/mod.rs`: `acceleration: slope.map_or(Vector3::ZERO,`
- `attitude/guidance.rs`: `Self::Straight(s) => Box::new(Mover { frame, path: move |date: Epoch| s.after(date.since(start)).parts() }),`
- `events/flying.rs`: `Detector { response: Response::Restart, ..corners(&dates).ok_or(start)? }`
- `events/flying.rs`: `dates.dedup();`
- `events/flying.rs`: `self.flight.below = date;`
- `events/flying.rs`: `if self.remembers && let Some(r) = &mut self.recent[k] { r.turned = self.turns.get(turn).copied(); }`
- `events/flying.rs`: `if law.is_some() && course.flight.has_effects() && !course.remembers && course.turned(course.flight.below).is_`
- `analytical/flight.rs`: `below: self.start, effects`
- `events/flying.rs`: `f.sky.tree.remembers() || std::iter::once`
- `events/flying.rs`: `(i + 1, l.clone())`

## AttitudeFrames: 8

- `ellipsoid/field.rs`: `if p.latitude.value() > FRAC_PI_2 {`
- `attitude/framed/looks.rs`: `if self.inertial == self.ground { return Some(seen(place).0); }`
- `attitude/framed/looks.rs`: `look.from_ground() && self.inertial != self.ground`
- `frames/interpolated.rs`: `(t.shifted(dt), f.shifted(dt))`
- `attitude/framed/looks.rs`: `self.axes[0].cross(self.axes[1]) != Vector3::ZERO &&`
- `attitude/framed/ground.rs`: `Rotation::aligning([sight, sight.cross(velocity).normalize()], [Vector3::PLUS_K, Vector3::PLUS_J])`
- `gnss/attitude.rs`: `if aside == Vector3::ZERO { lost.set(true); }`
- `gnss/attitude.rs`: `if sun.norm() * momentum.norm() == 0.0 { return None; }`

## BuiltEstimation: 3

- `estimation/built.rs`: `if step.forward() { date > end } else { date <= end }`
- `estimation/built.rs`: `self.builder.mass = state.mass;`
- `estimation/built.rs`: `self.builder.set_numbers(&self.builder.numbers()).map_err(|_| Unfit::Stuck)?;`

## BurnEstimation: 5

- `estimation/filter.rs`: `self.timings.set(k, s.model.parameters, &places.coefficients(k, &values)); } self.parameters`
- `propagation/partials/whole.rs`: `&& !(before && f.t == t)`
- `propagation/partials/mod.rs`: `Course::<N>::new(&calm, parameters, start, state, steps)`
- `propagation/partials/whole.rs`: `if k + 1 < ends.len() { &calm } else { forces }`
- `propagation/partials/mod.rs`: `motion.work.turning = true;`

## BurnPartials: 9

- `propagation/partials/whole.rs`: `if forward { f.t <= t &&`
- `propagation/partials/whole.rs`: `&& (has(Limit::Median) || has(Limit::Duration))`
- `propagation/partials/whole.rs`: `m.forces.iter().position(which)`
- `propagation/partials/whole.rs`: `motion.work.turning = true;`
- `propagation/maneuvers.rs`: `if whole && plain =>`
- `propagation/ode.rs`: `self.y1[..controlled].iter()`
- `tests/replay/calls/mod.rs`: `&& (given.is_none() || result.is_ok())`
- `propagation/partials/forces.rs`: `if e.has(force, *p) { self.flow[k]`
- `propagation/partials/forces.rs`: `if e.has(force, *p) { self.flow[k]`

## Calendar: 3

- `time/text.rs`: `if whole % 86400 < 0 || fraction < 0 { return None; }`
- `time/calendar.rs`: `let cycles = (self.year - 2000).div_euclid(400);`
- `time/offset.rs`: `x.wrapping_mul(10).wrapping_add((b - b'0') as i32)`

## Ccsds: 16

- `ccsds/names.rs`: `if (88..100).contains(&year) { year + 1900 }`
- `ccsds/aem.rs`: `(false, false) => start <= old`
- `ccsds/cdm.rs`: `v.iter().all(|x| !x.is_nan())`
- `ccsds/write.rs`: `matches!(block.table.keys[i].kind, Type::Vector("1")) => {`
- `ccsds/token.rs`: `let content = before.trim_end_matches([' ', '\t']);`
- `ccsds/xml.rs`: `raw.replace("\r\n", "\n").replace('\r', "\n").into()`
- `ccsds/block.rs`: `let (row, column) = (i.max(j), i.min(j));`
- `ccsds/block.rs`: `c.is_ascii_alphanumeric() || c == b'-' || c == b'_');`
- `ccsds/block.rs`: `"yes" | "true" => true, "no" | "false" => false`
- `ccsds/ndm.rs`: `|| !ndm.messages.is_empty() { return`
- `ccsds/ndm.rs`: `&& ROOTS.contains(&name)`
- `ccsds/aem.rs`: `None if rate => return Ok(true),`
- `ccsds/aem.rs`: `let Some(order) = layout.order else { return Ok(true) };`
- `ccsds/acm.rs`: `words(line).nth(fields.len())`
- `ccsds/tdm.rs`: `(self.kinds, self.epochs, self.values) = Default::default();`
- `ccsds/aem.rs`: `if self.metadata.require(&["REF_FRAME_A", "REF_FRAME_B"]).is_err() { return Ok(None); }`

## Control: 2

- `control/mod.rs`: `if a.0[0].value().is_nan() { a.0[0] } else { T::ZERO }`
- `control/shooting.rs`: `Ok(y)`

## Conversion: 2

- `math/levenberg_marquardt.rs`: `if s > longest { (next, longest) = (i, s); }`
- `math/levenberg_marquardt.rs`: `sum.abs() / (triangle.norms[pj] * current_cost)`

## Correction: 3

- `measurements/correction.rs`: `Kind::ArrivalTime { .. } | Kind::TurnAroundRange { .. }`
- `ionosphere/klobuchar.rs`: `((turns + 0.11) / 0.0137).inverse()`
- `measurements/correction/atmosphere.rs`: `s[k] = within(at, station.limits.shift[k])`

## Covariance: 1

- `covariance/frames.rs`: `if turns && from != Variables::Cartesian { return None; }`

## Crd: 1

- `crd.rs`: `None => self.configuration.iter().find(|c| c.kind == 0) }`

## Daf: 1

- `daf.rs`: `sum::<usize>().div_ceil(NUMBERS))`

## DamagedFiles: 18

- `gnss/antenna.rs`: `if let Some(i) = same { self.antennas.remove(i); }`
- `gnss/antenna.rs`: `self.note("a frequency given twice")?; self.pools[pool][i] = pattern;`
- `gnss/antenna.rs`: `let shared = left.peek().is_some_and(|next| next.1 == pool);`
- `gnss/almanac.rs`: `GnssDate::new(week, limited_time(seconds), Calendar::Gps, rollover)?; let mut out`
- `orbex.rs`: `if !digits { return self.lose("not a date"); }`
- `daf.rs`: `if count <= 0 { return Ok(next); }`
- `data.rs`: `if versions.is_none() && format != EopFormat::C04 { continue; }`
- `data.rs`: `if empty { how.must(0, why).map_err(Stop::File)?; return Err(Stop::Enough); }`
- `data.rs`: `if how.ends() { Self::All(why) } else { Self::File(why) }`
- `frames/eop_files.rs`: `Some(days.map_or((mjd, mjd), |(a, b)| (a.min(mjd), b.max(mjd))))`
- `time/leaps.rs`: `if values.is_some() && ended {`
- `time/leaps.rs`: `if self::title(last_line).is_some_and(|t| !seen.contains(&t)) {`
- `propagation/icgem.rs`: `if self.drifts.is_empty() { std::array`
- `propagation/icgem/formats.rs`: `if d[0].is_nan() { *d = [0.0; 2]; }`
- `propagation/icgem/formats.rs`: `Some(drifts.map_or((n, m), |d| (d.0.max(n), d.1.max(m))));`
- `magnetic.rs`: `if n <= secular_degree && m <= secular_degree {`
- `atmosphere/weather.rs`: `*ap = number(47 + 4 * i, 50 + 4 * i)?;`
- `gnss/rinex.rs`: `let date = if second.is_nan() { Epoch(TimeOffset::NAN) } else { scale.to_epoch(&date) };`

## DataPlaces: 2

- `data/places.rs`: `filter(|p| !p.as_os_str().is_empty())`
- `data/places.rs`: `if !path.is_dir() && !is_archive {`

## DataSet: 55

- `data.rs`: `w[1].date.since(w[0].date) > longest_gap`
- `bodies/files.rs`: `(1.4e11..=1.6e11)`
- `bodies/files.rs`: `(80.0..=82.0)`
- `bodies/files.rs`: `own.components = 6;`
- `bodies/files.rs`: `(own.scale, own.tcb) = (Scale::Tcb, true);`
- `bodies/files.rs`: `Some(c) => c.1 = value, None`
- `bodies/files.rs`: `others.extend(all.map(|track| (body, track)));`
- `context/gravity.rs`: `(GravityFormat::Grgs, Arc::new(names::grgs)), (GravityFormat::Sha, Arc::new(names::sha))`
- `context/gravity.rs`: `if enough(kept) { data.nothing(how).map_err(Stop::why)?; } else {`
- `context/gravity.rs`: `{ return Err(Stop::Unfit); }`
- `propagation/icgem/limited.rs`: `path.contains("2008")`
- `context/weather.rs`: `if !all.has_fluxes() { return`
- `atmosphere/weather.rs`: `self.days.dedup_by_key(|d| d.date);`
- `context/earths.rs`: `From { longest_gap: seconds, ..f }`
- `context/earths.rs`: `|name, format| files(name, conventions, format)`
- `bodies/files.rs`: `start <= to && from.since(start) <= self.duration + 0.001`
- `bodies/files.rs`: `if left.iter().any(|at| at.archive == file.at.archive) { continue; }`
- `bodies/files.rs`: `if ![0, 8].iter().all(|&at| is_day(record.double(at))) { return Ok(Some(bad("a record without dates"))); }`
- `bodies/files.rs`: `Ending::Next(_) => fault != Some(Fault::File) }`
- `bodies/files.rs`: `if place && file.at.archive.is_none() { ends = true; break; }`
- `bodies/files.rs`: `outside[id] = true;`
- `bodies/files.rs`: `file.reads(around(date)[1]) > k &&`
- `bodies/files.rs`: `Some(read).filter(|_| first < last)`
- `bodies/files.rs`: `for place in 0..=self.read.iter().map(|f| f.at.place).max()? {`
- `data.rs`: `if read.is_ok() { return Err(Stop::Place(why.clone())); }`
- `data.rs`: `if next && matches!(used, Err(Stop::File(_))) { all.add(used)?; break; }`
- `propagation/icgem/limited.rs`: `fill(i, &mut varying.parts[part].base);`
- `atmosphere/solar.rs`: `if impossible { return`
- `atmosphere/weather.rs`: `if impossible { return`
- `atmosphere/weather.rs`: `if !whole { return Ok(()); }`
- `bodies/files.rs`: `bytes.len() < 2860 || Header::size(bytes).1.is_some_and(|n| 2 * n > bytes.len())`
- `bodies/files.rs`: `f.fault == Some(Fault::Place) && f.dates == always &&`
- `bodies/files.rs`: `if name.is_empty() || self.size`
- `bodies/files.rs`: `all[k].starts[piece].0 = just_after(start);`
- `bodies/files.rs`: `let [mut first, mut last] = [1.0e15, -1.0e15].map(|t| Epoch::J2000.shifted(t));`
- `propagation/icgem.rs`: `if ends { how.end(`
- `data.rs`: `return Err(Stop::Enough); }`
- `context/weather.rs`: `if all.has_one_month() { return`
- `bodies/files.rs`: `[1.0, 2.0].map(|k| [last,`
- `bodies/files.rs`: `[1.0, 2.0].map(|k| [last,`
- `bodies/files.rs`: `last.shifted(step * k)`
- `bodies.rs`: `from.0 + scale.offset_from_tai(from) + noon`
- `context/gravity.rs`: `if reader.format == GravityFormat::Sha { [usize::MAX; 2] } else { [degree, order] }`
- `propagation/icgem/formats.rs`: `if twice { return`
- `bodies/files.rs`: `if why.is_some() && !cut`
- `propagation/icgem/formats.rs`: `if impossible { how.end(`
- `propagation/icgem/formats.rs`: `if table.is_none() { short = Some(found.min(wanted.degree)); }`
- `bodies/files.rs`: `without_lonely(all);`
- `bodies/files.rs`: `if from < first || to > last { return`
- `context/bodies.rs`: `files.add_like_orekit(file.records()`
- `context/gravity.rs`: `Stop::File(why) if breaks => Stop::Place(why), e => e`
- `atmosphere/forecast.rs`: `if read.is_ok() && whole {`
- `atmosphere/forecast.rs`: `if read.is_ok() && whole {`
- `atmosphere/solar.rs`: `if !whole { return Ok(()); }`
- `propagation/icgem/formats.rs`: `.is_some_and(|before| !is_free(before))`

## DelayPartials: 9

- `troposphere/weather.rs`: `33.93711047 + t.inverse() * -6343.1645`
- `troposphere/source.rs`: `table.field_zenith(a.point.altitude).and_then(|_| table.field_slant(a.point.altitude, elevation, constant))`
- `geodetic.rs`: `longitude.v += PI;`
- `ionosphere/nequick/partials.rs`: `!galileo || h.value() >= 100.0`
- `geodetic.rs`: `a > b + 27`
- `geodetic.rs`: `k(a * a / (a * g))`
- `geodetic.rs`: `k(a * a * (g * g) / a)`
- `geodetic.rs`: `if r.value() <= THRESHOLD * z.value().abs() {`
- `troposphere/source.rs`: `h * G::constant(dry)`

## DensityGradient: 2

- `atmosphere/gradient/jacchia_bowman.rs`: `let below = if km.value() < 500.0`
- `atmosphere/gradient/msis.rs`: `if ground.value() < ZN2[0] {`

## EarthFrames: 3

- `frames/eop.rs`: `if e.lod.is_nan() { e.lod = -JULIAN_DAY * ut1; }`
- `frames/eop.rs`: `.map(|[a, _, b, _]| [a, b])`
- `frames/eop_c04.rs`: `"08" => ItrfVersion::I2008`

## Effects: 2

- `events/scene.rs`: `g.is_nan() && !self.at.p.x.is_nan()`
- `events/flying.rs`: `scene.attitude.is_defined(p, v)`

## EopFiles: 1

- `frames/eop.rs`: `[(134..154, 16..55), (154..165, 57..78), (165..185, 95..134)]`

## EphemerisFile: 2

- `ephemeris/iirv.rs`: `if x >= 0.0 || n == 0 { " " }`
- `ephemeris/iirv.rs`: `short |= n == 0 && vectors.len() == 1 &&`

## Escort: 1

- `relative/mod.rs`: `1.0 + self.open * cos(anomaly) <= 0.0`

## Estimation: 20

- `estimation/batch.rs`: `let large = columns[0].len() * columns.len() > 4096;`
- `estimation.rs`: `o.bias[..o.quantity.width()].iter().flatten().nth(j) == Some(&other)`
- `estimation/unscented.rs`: `numbers.is_outlier(&last, self.count + 1, None)`
- `estimation/unscented.rs`: `state[6] = ends[k][6];`
- `propagation/maneuvers.rs`: `nominal: thrust, ..self }`
- `estimation.rs`: `clock: self.clock.changed(0, now)`
- `estimation.rs`: `sender.clock.changed(3, now)`
- `measurements/correction/links.rs`: `i == first + AMBIGUITY {`
- `estimation.rs`: `if value < least { least } else`
- `estimation.rs`: `if value > most { most } else`
- `estimation.rs`: `self.numbers.iter().find(|n| n.0 == other)`
- `measurements.rs`: `{ emitter: emitter.changed(9, 22, now) }, Kind::BistaticRangeRate`
- `measurements.rs`: `if offset == self.offset { other } else { other.with_offset(offset) }`
- `measurements.rs`: `Kind::Phase { wavelength, ambiguity: now.of(AMBIGUITY, ambiguity) }`
- `troposphere/delays.rs`: `((sine + 0.01) * lift(a)`
- `estimation/noise.rs`: `row[i] = variance(i)`
- `measurements.rs`: `self.with_clock(self.clock.changed(first, now)).on_shifted_earth(shift)`
- `measurements.rs`: `{ emitter: emitter.changed(9, 22, now) }, Kind::BistaticRangeRate`
- `estimation.rs`: `o.found.iter().rposition(`
- `estimation/batch.rs`: `let mut columns = transposed(&inverse);`

## Event: 14

- `events/measures.rs`: `if dot.v >= 0.0 { rate } else { -rate }`
- `events/handlers.rs`: `(true, false) if restart(false)`
- `events/driven.rs`: `Stop => [(Median, 0.5 * delta), (Duration, delta)]`
- `events/driven.rs`: `let mut dates = vec![self.start, self.stop];`
- `events/driven.rs`: `threshold: 1.0e-10`
- `math/sphere/boundary.rs`: `if parts().any(|a| holds`
- `math/sphere/outline.rs`: `self.edges[previous].length += self.edges[next].length;`
- `propagation/sunlight.rs`: `if d.value() >= 0.0 { d + root }`
- `refraction.rs`: `e > -2.0 && e < 89.89`
- `events/live.rs`: `fast::min(-f64::MIN_POSITIVE, fast::min(-g, g))`
- `events/live.rs`: `let up = before >= 0.0;`
- `events/live.rs`: `while delta.abs() >= 3.5 {`
- `events/live.rs`: `Unset if g < 0.0 => if !increasing { if forward { Same } else { Negative } }`
- `events/measures.rs`: `Self::Ellipse { shape, margin } => shape.offset(sight, margin + radius.abs() + 0.01) + radius - margin,`

## FieldAttitude: 3

- `attitude/framed/field.rs`: `if place.acceleration.0.iter().all(|a| a.is_zero()) { return`
- `attitude/framed/field.rs`: `Ok(StampedPlace { at: seen.at,`
- `math/field_elliptic.rs`: `x * carlson(T::ONE, -T::ONE * x2 + 1.0, -self.m * x2 + 1.0)`

## FieldCollision: 1

- `collision/field.rs`: `vr > 9.0 && vr <= 25.0`

## FieldCovarianceFrames: 1

- `covariance/field.rs`: `(Local(a), Local(b)) if a == b => (*covariance, to),`

## FieldDetector: 2

- `propagation/field/measures.rs`: `g.value().abs() < 0.5 * PI`
- `propagation/field/measures.rs`: `Memory::Dates(dates.first)`

## FieldDsstPropagator: 13

- `propagation/field/dsst.rs`: `if let Some(k) = self.dates.iter().position(|d| *d == at) { self.terms[k] = terms; return; }`
- `propagation/field/dsst.rs`: `e, ..Auxiliary::new([a, k, h, q, p, longitude])`
- `propagation/field/dsst.rs`: `body.unwrap_or(frame), frame, at, false)?;`
- `propagation/field/dsst.rs`: `j2_squared(x, own, field`
- `propagation/field/dsst.rs`: `let now = t.angles();`
- `propagation/field/dsst.rs`: `new.set_attraction(T::from(mu));`
- `propagation/field/dsst.rs`: `let xy = |v: Vector3| if for_rates {`
- `propagation/field/ode.rs`: `let started = if begun { Ok(()) }`
- `dsst.rs`: `/ (a2.square() * eta);`
- `propagation/field/dsst.rs`: `orbit.get(Longitude(Anomaly::Eccentric)).ok_or(Error::Orbit)?;`
- `dsst/third_body.rs`: `let c2 = c.square();`
- `propagation/field/numerical.rs`: `let told = if last { steps.last(&leg)`
- `propagation/field/numerical.rs`: `if !self.seen.is_empty() { self.here(at)?; }`

## FieldEncounter: 5

- `lof/field.rs`: `if are_zero(&place.acceleration.0) {`
- `lof/field.rs`: `if are_zero(&place.acceleration.0) {`
- `lof/field.rs`: `[position, velocity, acceleration].iter().all(|v| are_zero(&v.0[..2]))`
- `lof/field.rs`: `[position, velocity, acceleration].iter().all(|v| are_zero(&v.0[..2]))`
- `collision/field/encounter.rs`: `p.velocity.z], attractions[i])?;`

## FieldEnvironment: 2

- `atmosphere/gradient/mod.rs`: `let day = mjd.value().floor();`
- `atmosphere/gradient/msis.rs`: `if lowest { x * x } else { x.square() }`

## FieldForce: 5

- `propagation/field/forces/gravity.rs`: `turn.rotation.apply(origin.acceleration) - own`
- `propagation/field/forces/gravity.rs`: `sum = Some(sum.map_or(a, |sum| sum + a));`
- `propagation/field/forces/craft.rs`: `let across = along * (-2.0 * panel.area)`
- `propagation/field/forces/light.rs`: `for j in i + 1..hiding.len() {`
- `propagation/field/forces/light.rs`: `Some((date, frame)) if last.sun.is_none() && date == at.date =>`

## FieldFrame: 3

- `frames/transform.rs`: `let above = step(frame)?;`
- `frames/tree/field_states.rs`: `self.transform_boxed::<FieldKinematicTransform<T>>(from, to, date).map(|t| apart(|| t.position_velocity(p, v))`
- `frames/tree/field_states.rs`: `let place = orbit.place().ok_or(FrameError::NoOrbit)?; if from == to { return Ok(place.velocity); } Ok(self.po`

## FieldGnssPropagator: 7

- `propagation/field/gnss.rs`: `let size = Real::abs(a);`
- `propagation/field/gnss.rs`: `while t.value() > 0.5 * cycle { t = t - cycle; }`
- `propagation/field/gnss.rs`: `while t.value() < -0.5 * cycle { t = t + cycle; }`
- `propagation/field/gnss.rs`: `(elements[0] * (-elements[1] + 1.0)).value() < 0.0`
- `propagation/field/gnss.rs`: `Variables::Keplerian(Anomaly::Eccentric), place`
- `propagation/field/gnss.rs`: `self.mass = state.mass;`
- `propagation/field/formula.rs`: `Arc::clone(&self.original.as_deref().unwrap_or(&self.common).law)`

## FieldGround: 1

- `lof/field.rs`: `self.rotation_at(&moving, [position, velocity, acceleration].iter().all(|v| are_zero(&v.0[..2])))`

## FieldIntelsatPropagator: 2

- `propagation/field/intelsat.rs`: `/ 86400.0;`
- `propagation/field/intelsat.rs`: `((lat_c * lat_c - lat_s * lat_s) * 0.5)`

## FieldIonosphere: 1

- `ionosphere/partials.rs`: `<= dt[1].value().abs() { 0 }`

## FieldNumericalPropagator: 21

- `propagation/field/ode.rs`: `Method::RungeKutta4(_) => next = h,`
- `propagation/field/ode.rs`: `{ -T::from(h.abs()) }`
- `propagation/field/ode.rs`: `if past_end(here.t + next) { next = end - here.t; }`
- `propagation/field/ode.rs`: `problem.step(&part.part(part.from.clone(), stop.clone()), forward, true)?;`
- `propagation/field/ode.rs`: `problem.restart(&here, (end - here.t).value() >= 0.0)?;`
- `propagation/field/ode.rs`: `if control.absolute.len() != control.relative.len() ||`
- `propagation/field/ode.rs`: `1.0e-12 * start.t.value().abs()`
- `propagation/field/numerical.rs`: `if let Some((t, g)) = self.seen[event] && t == at.t.value() { return Ok(g); }`
- `propagation/field/numerical.rs`: `self.seen.fill(None);`
- `propagation/field/numerical.rs`: `if passed >= waiting.len() { break; }`
- `propagation/field/numerical.rs`: `for live in &mut self.live { live.restart(forward); }`
- `propagation/field/integrated.rs`: `if self.locate(t, &self.steps[low]) <= 0 { return found(low); }`
- `propagation/field/integrated.rs`: `let k = self.index.get();`
- `propagation/field/integrated.rs`: `let date = if at.since(&self.reference).value() == point.t.value() { *at }`
- `propagation/field/integrated.rs`: `self.steps.at(at.since(&self.start))`
- `propagation/field/forces.rs`: `Self::LargestComponent => greater(x, greater(y, z))`
- `propagation/field/forces.rs`: `if now == 0.0 { now =`
- `propagation/field/forces.rs`: `let sign = if forward { T::ONE } else { -T::ONE };`
- `propagation/field/forces.rs`: `mass, mass_rate: T::ZERO, extra`
- `propagation/maneuvers.rs`: `Some(c) if c.0 == date => c.1 = on, _ => self.changes.insert(i, (date, on))`
- `propagation/field/numerical.rs`: `frame: *frame, reference: *reference, start,`

## FieldOrbit: 14

- `coordinates.rs`: `ratio * 4.0 * pv`
- `coordinates/turn.rs`: `-(k2 * T::combine3(r, d))`
- `coordinates/turn.rs`: `if (0..2).any(|i| sizes[i] <= threshold && left[i] >= threshold) { return None; }`
- `math/field_rotation.rs`: `Self(q.map(|q| inverse * q))`
- `math/field_rotation.rs`: `let k = (q0 * n * 2.0).inverse();`
- `orbits/field/elements.rs`: `if circular { -x + 1.0 } else { T::ONE - x }`
- `orbits/field.rs`: `!((a * (-x + 1.0)).value() < 0.0)`
- `orbits/field.rs`: `if p == Vector3::ZERO && !(a.scale(p.norm_sq()).norm() < mu.value() * 1e-9) { return None; }`
- `orbits/field.rs`: `turn(from, self.values[0].value() < 0.0, [`
- `orbits/orbit.rs`: `} else if i > 2 && backward { f64::NAN } else`
- `orbits/orbit.rs`: `{ mean_motion(y[0], mu) } else { (mu / y[0]).sqrt() / y[0] }`
- `orbits/any.rs`: `if self.forced { Self::with_rates(variables, values, rates, self.mu)? }`
- `orbits/blend.rs`: `a.scale(T::ONE - w) + b.scale(w)`
- `orbits/blend.rs`: `x * y + T::from(c)`

## FieldPropagator: 10

- `propagation/field/common.rs`: `spans.change_after(at, thing.clone(), false);`
- `propagation/field/formula.rs`: `if F::ASKS_FORMER { self.initial()?; }`
- `propagation/field/formula.rs`: `let end = self.state(&end.at())?;`
- `propagation/field/formula.rs`: `self.original.as_deref().unwrap_or(&self.common).initial.frame()`
- `propagation/field/steps.rs`: `while forward != next.is_after(&end)`
- `propagation/field/steps.rs`: `if !self.goes_on { self.states.clear(); }`
- `propagation/field/laws.rs`: `if tree.plain().is_inertial(self.inertial) { Ok(()) }`
- `propagation/field/stored.rs`: `let attitude = law.attitude(tree, &state.path, at, state.frame())?;`
- `propagation/field/stored.rs`: `|| how.most() > states.len()`
- `propagation/field/formula.rs`: `if let Some(original) = &self.original { self.formula.answers(self.tree, &*original.law, at)?; }`

## FieldSpacecraftState: 2

- `propagation/field/interpolation.rs`: `|s| s.attitude.stamped.at.date)`
- `propagation/field/interpolation.rs`: `&& !tree.plain().is_inertial(part.frame)`

## FieldSwitching: 4

- `attitude/framed/following.rs`: `relay.transition.is_none().then(||`
- `attitude/framed/switching.rs`: `if let Phase::Slew(slew) = &spans[here].1 { slew.range[1] } else { start }`
- `attitude/framed/switching.rs`: `if k > 0 && matches!(spans[k].1, Phase::Slew(_)) { spans[k - 1].0 } else { start }`
- `attitude/framed/field.rs`: `&self.laws()[slew.laws[usize::from(slew.forward)]]`

## FieldTime: 8

- `math/vector.rs`: `if ARRAYS || n > 4 { low += sum; }`
- `math/scalar.rs`: `if ex > ey + 27 { return Real::abs(self); }`
- `math/scalar.rs`: `if x.is_nan() || y.is_nan() { return Self::from(f64::NAN); }`
- `time/field.rs`: `self.shift.addendum().is_zero()`
- `time/field.rs`: `(time.to_f64() / JULIAN_DAY).floor()`
- `frames/sidereal.rs`: `+ T::from(PI) }`
- `time/interpolation.rs`: `n.saturating_sub(2).saturating_sub((self.points - 1) / 2)`
- `time/interpolation.rs`: `tolerance.unwrap_or(1e-9)`

## FieldTlePropagator: 7

- `tle/field.rs`: `e.value() > MAX_E`
- `tle/field.rs`: `let xinc = normalize_angle(xinc, T::ZERO);`
- `tle/field.rs`: `time = time + dt;`
- `tle/field.rs`: `let left = (t - time).value();`
- `tle/field.rs`: `k[3] == 0.0 { sum }`
- `propagation/field/tle.rs`: `Self::from_orbit(mean, T::ZERO)`
- `propagation/field/tle.rs`: `osculating(&model, &at, bstar)?, teme)?`

## FieldTransform: 2

- `frames/field.rs`: `self.rotation.apply(plus(self.translation, p))`
- `frames/field.rs`: `[1.0, 2.0, 1.0, 1.0], [a, rate.cross(v), rate.cross(rate.cross(p)), acceleration.cross(p)]`

## FieldTroposphere: 2

- `troposphere/delays.rs`: `let z = at_most(z, 0.5 * PI);`
- `troposphere/source.rs`: `Gradients::Zero => [T::ZERO; 2],`

## FieldZonalPropagator: 8

- `propagation/field/zonal.rs`: `&Zonal { mu: mu.value(), ..*field }, m2.value())?`
- `propagation/field/zonal.rs`: `osculating.semi_major_axis().value() < field.radius`
- `propagation/field/eckstein_hechler.rs`: `s2.value() < 1.0e-10`
- `propagation/field/eckstein_hechler.rs`: `(s2.value() - 4.0 / 5.0).abs() < 1.0e-3`
- `propagation/field/eckstein_hechler.rs`: `let s6 = s2 * s4;`
- `propagation/field/brouwer_lyddane.rs`: `e.value() >= 1.0`
- `propagation/field/brouwer_lyddane.rs`: `if self.i_long[0].value().is_finite()`
- `propagation/field/brouwer_lyddane.rs`: `Anomaly::True).ok_or(Error::Orbit)?, turns)`

## FlightMatrices: 1

- `gnss/partials.rs`: `if mismatched(elements[0].v, elements[1].v) { return`

## Force: 4

- `forces/engine.rs`: `if now == 0.0 { return g(0, later(0)) > 0.0 && forward; }`
- `forces/drag.rs`: `self.shapes.values().flatten().any(|s| s.hull.turns())`
- `geodetic.rs`: `sp * (0.0 + n * (g * g))`
- `propagation/maneuvers.rs`: `Some(c) if c.0 == date => c.1 = on, _ => self.changes.insert(i, (date, on))`

## ForceEstimation: 5

- `forces/partials/craft.rs`: `/ x.mass())`
- `forces/partials/craft.rs`: `(x.mass() * 2.0)`
- `forces/partials/craft.rs`: `force.scale(x.mass().inverse())`
- `propagation/partials/forces.rs`: `let factor = Gradient::<1>::variable(0, mass).inverse()`
- `propagation/partials/forces.rs`: `Gradient::constant(norm.v) / Gradient::<1>::variable(0, mass)`

## ForceFit: 12

- `conversion.rs`: `elements[i].first }), others)`
- `conversion.rs`: `return Err(Unfit::NotCartesian)`
- `conversion/parameters.rs`: `return Err(Unfit::Inconsistent(i));`
- `propagation/partials/mod.rs`: `if onward { date <= there }`
- `propagation/partials/whole.rs`: `if fits { plan.shown`
- `propagation/partials/whole.rs`: `Plan { overdue: fits,`
- `conversion.rs`: `if start.is_empty() { return Err(Unfit::NoOrbit); }`
- `attitude.rs`: `axes.is_defined_with_rate(p, v)`
- `conversion.rs`: `if state[6] <= 0.0 ||`
- `conversion.rs`: `filter(|d| d.selected).map_or`
- `conversion.rs`: `=> Path::BrouwerLyddane(field, m2?)`
- `conversion.rs`: `fly(&mut flight, scene`

## ForcePartials: 12

- `forces/partials/light.rs`: `moving + (turning - rate)`
- `events/mod.rs`: `| Self::Night { .. } => true`
- `propagation/partials/mod.rs`: `self.work.with_rate = true;`
- `events/varied.rs`: `Some(least(date.since_epoch(*start), -date.since_epoch(*end)))`
- `events/varied.rs`: `Some(-through(elevation, air) + *dusk)`
- `events/varied.rs`: `separation - hidden + size`
- `events/varied.rs`: `separation - hidden - size`
- `events/varied.rs`: `if let Sieve::Enabled(_, asked) = sieve { *asked = false; }`
- `events/varied.rs`: `Self::Opposite => -g,`
- `events/varied.rs`: `Self::Positive => most(constant(f64::MIN_POSITIVE), most(-g, g)),`
- `events/varied.rs`: `Self::Negative => least(constant(-f64::MIN_POSITIVE), least(-g, g)),`
- `propagation/partials/mod.rs`: `{ w.stand(k); }`

## FrameFit: 1

- `math/levenberg_marquardt.rs`: `parameter = max(low, parameter + correction);`

## FrameTree: 9

- `frames/tree/change.rs`: `if change == FullTransform::IDENTITY { change } else`
- `frames/tree/change.rs`: `for child in children { self.settle(child, frame); }`
- `frames/tree/change.rs`: `self.changes.len() > self.most`
- `frames/tree/change.rs`: `*asked = self.asked; self.order.insert(self.asked, date.clone());`
- `frames/tree/change.rs`: `T::latest(&mut kept()).put(date, change);`
- `frames/tree/moving.rs`: `if v.x.is_nan()`
- `frames/tree/moving.rs`: `translation: -self.mover.position(tree, self.parent, date)`
- `frames/tree/moving.rs`: `station.frame().into(), name, false)`
- `orbits/orbit.rs`: `let ahead = reached(&self.kepler_shifted(dt)?)?;`

## FreeEvent: 1

- `events/scene.rs`: `let [p, v, _] = e.state_in((*b).into(), frame, Moment::new(self.date)); return (p, v);`

## FreeForce: 7

- `propagation/free.rs`: `let outcome = integrate(&mut motion, state, end.since(start), steps, &wanted, |i, y, _| output(i, y)); if moti`
- `forces/light.rs`: `s.seen.is_some() && sun.norm() < 2.0 * SUN_RADIUS`
- `forces/light.rs`: `if s.seen.is_some() && sun == Vector3::ZERO`
- `propagation/mod.rs`: `self.left_range |= self.work.inside;`
- `propagation/free/seen.rs`: `(None, (above, StaticTransform { translation: -self.position(body.into(), above, date, earth, &[]), rotation:`
- `propagation/ode.rs`: `if ddy.is_nan() { return ddy; }`
- `forces/mod.rs`: `is_some_and(|law| law.has_no_axes(q))`

## FreeMotion: 3

- `propagation/free/shooting.rs`: `if key >= count`
- `propagation/partials/mod.rs`: `y[3..6].iter().any(|v| v.is_infinite())`
- `propagation/free/varied.rs`: `FieldTurn::aligning([sight.normalized(), normal], axes, 1.0e-6).is_some()`

## FreePartials: 14

- `propagation/free/varied.rs`: `let q = if moving {`
- `propagation/free/varied.rs`: `p.x == 0.0 && p.y == 0.0 && self.same(law)`
- `propagation/partials/forces.rs`: `self.whole && burn.own`
- `propagation/partials/forces.rs`: `to_earth, self.whole && burn.own)`
- `propagation/partials/mod.rs`: `+ watching + plane;`
- `propagation/free/shooting.rs`: `if patches.iter().enumerate().any(`
- `propagation/maneuvers.rs`: `burn.own && work.with_rate`
- `propagation/free.rs`: `!(rates && matches!(law, Attitude::Nadir(_)))`
- `forces/partials/light.rs`: `if !seen.within(own) { return None; }`
- `forces/partials/light.rs`: `Place::Moon => TURNING_MOON, Place::Earth`
- `propagation/free/seen.rs`: `of(|x| x.d[0], p.0)`
- `forces/partials/light.rs`: `Some(Gradient { v: self.round_edge(k, p, Triple::from(seen.body(Body::Sun, s.date)))?.v, ..edge })`
- `propagation/partials/mod.rs`: `if self.free.is_some_and(|f| f.central.is_some()) { (self.underivable, self.left_range) = (true, true); }`
- `propagation/free.rs`: `_ => seen.lost(law, date) }`

## Generation: 6

- `measurements/generation.rs`: `if short[one] { over[one] = ends.len() - 1; }`
- `measurements/generation.rs`: `over.clone()`
- `measurements/generation.rs`: `last[next] = steps.len();`
- `propagation/mod.rs`: `ends.push(o.t);`
- `measurements/generation.rs`: `period * if n - down < 0.5 { down } else { down + 1.0 } - t`
- `measurements.rs`: `measured.shifted(received.since(measured))`

## Gnss: 3

- `gnss/rinex.rs`: `if message == Cnv1 { 1 } else { 2 }`
- `gnss/rinex.rs`: `(v < 4 || h.leap_seconds[0] >= 0)`
- `gnss/glonass.rs`: `(date.since(self.start) / 86400.0) as i32 + 1`

## GnssAttitude: 2

- `gnss/attitude.rs`: `let closing = beta * change <= 0.0;`
- `gnss/attitude.rs`: `else if motion.is_some() { self.turns.insert(turn); }`

## GnssFiles: 9

- `frames/eop_files.rs`: `found.iter().map(|o| (o.date, o.values)).chain(ends)`
- `frames/eop_files.rs`: `if psi != 0.0 && epsilon != 0.0`
- `gnss/observation.rs`: `if version > 3.0 { 4 } else { 1 }`
- `gnss/header.rs`: `if year >= 80 { 1900 + year }`
- `gnss/header.rs`: `if year < 100 { four_digits(year) }`
- `gnss/observation.rs`: `n > 12 || going_on`
- `gnss/observation.rs`: `Some(own) => (own.types)(&name)?.name, None`
- `gnss/observation.rs`: `0.5 * self.header.interval`
- `gnss/clock.rs`: `scanned(words.next()?)?`

## GnssFit: 2

- `gnss/factory.rs`: `satellite.orbit_at(toe, &self.frame.from_earth(earth, toe))?;`
- `gnss/orbit.rs`: `let rooted = self.elements[1] != 1.0;`

## GnssProcessing: 2

- `gnss/ambiguity.rs`: `wavelength.to_bits());`
- `gnss/dop.rs`: `(x + y + z + t).sqrt()`

## GravityFile: 8

- `propagation/icgem/formats.rs`: `r.3 <= r.2 + 1 &&`
- `propagation/icgem.rs`: `wanted.0.min(value.parse::<i32>().ok()?.try_into().ok()?)`
- `propagation/icgem.rs`: `if !(0..=24 * 60).contains(&(hour as i64 * 60 + minute as i64)) { return None; }`
- `propagation/icgem.rs`: `if in_header || empty ||`
- `propagation/icgem/formats.rs`: `["SIGMA C", "SIGMA S"].iter()`
- `propagation/icgem/formats.rs`: `["SIGMA C", "SIGMA S"].iter()`
- `propagation/icgem/formats.rs`: `if words.len() == 4 && !line.ends_with(blank) { return None; }`
- `propagation/icgem/formats.rs`: `count(orders)? as usize`

## Guidance: 7

- `attitude/guidance.rs`: `&mut self.here(world, other, from, Some(earth)))?;`
- `attitude/law.rs`: `around.satellite().filter(|s| axes.is_defined(s.position, s.velocity))`
- `attitude/law.rs`: `Self::Joined(laws) => joined(laws, date).map_or(date, |l| l.date(date)),`
- `propagation/ode.rs`: `Place::End => step.k[12]`
- `propagation/ode.rs`: `{ self.y1[i] = f64::NAN; }`
- `propagation/maneuvers.rs`: `if burn.thrust == 0.0 && !none { Vector3::ZERO }`
- `propagation/mod.rs`: `(self.guide.is_some() || self.work.inside)`

## Hostile: 2

- `orbits.rs`: `if m2 == 0.0 { return None; }`
- `time/scales.rs`: `if !self.ordered || date.0.is_nan() {`

## Impulse: 3

- `analytical/flight.rs`: `values[5] = normalize_angle(values[5], self.angle_alone(kind)?);`
- `events/scene.rs`: `let (p, v) = self.at.motion(); self.itrf()`
- `events/measures.rs`: `let (p, v) = s.at.motion(); let a`

## Integrator: 3

- `propagation/ode/methods.rs`: `done: stop || !restarted && reached`
- `propagation/ode/bulirsch_stoer.rs`: `+ (t4 * c_dot + t4_dot * c) / h;`
- `propagator/mean.rs`: `.steady().with(landed)`

## Interpolation: 2

- `orbits/orbit.rs`: `&& values[0] < 0.0 && x.v.is_nan()`
- `covariance/mapper.rs`: `(from.date.shifted(dt), &ahead)`

## Ionosphere: 2

- `ionosphere/nequick.rs`: `if h > self.hm_f1 { self.b1_top }`
- `ionosphere/ionex.rs`: `partition_point(|&k| k <= v)`

## Kepler: 1

- `orbits.rs`: `if !Lanes::splat(0.1).le(e1 + x * x / 6.0).all()`

## Lambert: 1

- `lambert.rs`: `crate::math::fast::min((tau / PI).floor(), i32::MAX as f64)`

## LambertCorrection: 1

- `control/corrector.rs`: `self.matrix = first;`

## Magnetic: 1

- `magnetic.rs`: `0.0066943799901413169961`

## Maneuver: 4

- `propagation/maneuvers.rs`: `exp(-sign * impulse.cost.of(delta_v) / (G0 * impulse.isp))`
- `propagation/maneuvers.rs`: `(y, kind, Anomaly::Eccentric, &[3, 4]`
- `propagation/mod.rs`: `if self.burns && y[6] <= 0.0 { self.ends(Fault::State); return [f64::NAN; 7]; }`
- `propagation/maneuvers.rs`: `(y, kind, Anomaly::True, &[4]`

## Math: 6

- `math/fast.rs`: `if y_exp > 1085`
- `math/fast.rs`: `if n < -2098 {`
- `math/lanes.rs`: `y.abs() < 10.0`
- `math/lanes.rs`: `-g + 13.07`
- `math/lanes.rs`: `let g = (-1.7168146928204136 * inv * inv + 8.0) * inv;`
- `math/fast.rs`: `if x == f64::INFINITY { return f64::INFINITY; } if x > 1e-6`

## MeanBatch: 2

- `dsst/follow.rs`: `if start == end { continue; }`
- `dsst/osculating.rs`: `if dates.last() == Some(date)`

## MeanElements: 1

- `dsst/roots.rs`: `(z * 0.5 * (z * 0.5) - e).at_least(0.0)`

## MeanEstimation: 9

- `measurements/correction/ends.rs`: `s.elements.map_or_else(|| r / (2.0 - r * s.velocity.norm_sq() / s.mu), |e| e.orbit.a)`
- `dsst.rs`: `let (t, y) = self.step.at(date.since(start), self.motion);`
- `estimation/mean.rs`: `self.ellipse(found).map(|_| (date, found, values))`
- `dsst/named.rs`: `Driver::of(name, reference, ATTRACTION, Driver::POSITIVE)`
- `dsst.rs`: `starting(Averaged::with(forces.joined(), date, state)`
- `estimation/mean.rs`: `if elements[0] < 0.0 { elements[0] = 0.0; }`
- `estimation/mean.rs`: `if self.point.len() > 6 => return Err(Unfit::Stuck)`
- `estimation/mean.rs`: `named.set(&d.name, g.at(g.start));`
- `estimation/mean.rs`: `if o.angle(Anomaly::Eccentric).is_nan() {`

## MeanEvents: 4

- `propagation/ode.rs`: `if self.whole { 0 } else { self.quiet() }`
- `propagation/ode.rs`: `if self.whole || since == 0.0 || left == 0.0`
- `dsst/course.rs`: `w.watching.restart(new.map_or(event.t, |n| n.0));`
- `dsst/course.rs`: `self.lost |= y[6] <= 0.0;`

## MeanPartials: 3

- `dsst/tesseral.rs`: `return [x.a * f64::NAN; 6] }`
- `dsst/third_body.rs`: `|| x.inverse() * i as f64`
- `dsst/roots.rs`: `first * first + second * second - p)`

## Measurement: 1

- `measurements/partials.rs`: `let again = Moment { date: handed_on(date.date, measured.date), ..date };`

## MessageStream: 1

- `ccsds/stream.rs`: `self.z < 0.0 && z >= 0.0`

## MessageTimes: 4

- `ccsds/times.rs`: `days as f64 + (seconds(&date, from_utc) - seconds(&first, 0)).to_f64()`
- `ccsds/times.rs`: `Some(counter.start + (1.0 + counter.drift) * date.since(origin))`
- `ccsds/write.rs`: `*s >= 1.0e-15 || s.is_nan()`
- `ccsds/odm.rs`: `.filter(|d| !d.0.is_nan()).ok_or("no EPOCH")?`

## MsisSettings: 2

- `atmosphere/msis.rs`: `matches!(value.abs(), 1 | 2)`
- `atmosphere/gradient/msis.rs`: `if ex.value() > 0.99999 { T::from(0.99999) } else { ex }`

## NamedEstimation: 1

- `measurements.rs`: `if dt.abs() <= 60.0 { Some(()) }`

## Ntrip: 2

- `gnss/ntrip.rs`: `delay *= self.retries.factor;`
- `gnss/ntrip.rs`: `rint(delay * 1000.0) as u64`

## NumericalEvent: 2

- `propagation/mod.rs`: `if self.left_range { return f64::NAN; }`
- `propagation/events.rs`: `let d = self.threshold;`

## Orbex: 2

- `orbex.rs`: `i == 5 && matches!(c, b'-' | b'.')`
- `orbex.rs`: `.all(|(c, flag)| c == b' ' || c == flag)`

## OrbitFactory: 1

- `orbits.rs`: `(a <= 0.0 || a.is_nan()) && 1.0`

## OtherFrames: 24

- `propagation/free/seen.rs`: `[[self.frame, self.ground], [self.ground, self.laws]].map(|[from, to]| self.way(from, to, date, earth, &[]));`
- `propagation/free/seen.rs`: `[[self.frame, self.ground], [self.ground, self.laws]].map(|[from, to]| self.way::<FullTransform>(from, to, dat`
- `propagation/free/seen.rs`: `_ => self.is_inertial(self.laws),`
- `forces/light.rs`: `Some(seen) => seen.between_shapes([all[i].place, all[j].place], s.date, still(earth)),`
- `propagation/free/seen.rs`: `translation: -self.position(body.into(), above, date, earth, &[])`
- `events/scene.rs`: `seen.between::<FullTransform>([self.own, to], self.date, earth).map_or_else(|| (self.nowhere(), NAN), |t| Tran`
- `events/scene.rs`: `seen.from_ground::<StaticTransform>(self.date, earth).rotation.compose(`
- `propagation/free/seen.rs`: `events::Frame::Teme => Node::Tree(teme),`
- `propagation/free/seen.rs`: `let Some(f) = tree.find_body(frame) { Node::Tree(f) }`
- `forces/mod.rs`: `density.is_nan() && !ground.goes_on(atmosphere, ellipsoid, s, seasons))`
- `propagation/free/seen.rs`: `while !self.is_inertial(above) {`
- `propagation/ode.rs`: `every_point = problem.doubts(&step.y1) || always;`
- `propagation/free/seen.rs`: `let [p, v, _] = if from == to { state } else {`
- `propagation/free.rs`: `if !seen.has_orbits() && !inertial {`
- `events/watching.rs`: `if self.orbits { mu } else { f64::NAN }`
- `dsst.rs`: `self.forces.seen.is_some_and(|seen| !seen.has_orbits())`
- `dsst.rs`: `seen.body(Body::Sun, date) == Vector3::ZERO`
- `propagation/partials/forces.rs`: `if elsewhere.is_some() { ground.down().position(p) }`
- `propagation/free/varied.rs`: `let p = Gradient::moved(p, |u| q.apply(u + t.translation), |u| q.apply(u));`
- `propagation/mod.rs`: `if dt == 0.0 { return w.at_start(k, t, &y, a); }`
- `forces/light.rs`: `if y.x.is_nan() { return y; }`
- `propagation/ode.rs`: `if !every_point && problem.may_refuse() {`
- `propagation/ode.rs`: `if step.k[12..].iter().any(|k| k[..P::CONTROLLED].iter().any(|r| r.is_nan()))`
- `dsst/osculating.rs`: `Auxiliary::of(&state).is_elliptic().then_some(state)`

## OtherTides: 1

- `tides/solid.rs`: `t * (0.00083 * ARC_SECOND / JULIAN_YEAR)`

## Parameters: 1

- `parameters/sequence.rs`: `held.partition_point(|s| s.0 <= Epoch::PAST_INFINITY).max(1) - 1`

## ParametersEstimation: 2

- `measurements/correction/atmosphere.rs`: `delay: d.value(), ..model`
- `estimation.rs`: `d.set(d.value());`

## Partials: 1

- `propagation/gravity/hessian.rs`: `h[3] = h[3] * u - m * m * (s * a[1] + o * a[0]);`

## Propagator: 21

- `propagator/formula.rs`: `let first = usable(self.state(start)?)?;`
- `propagator/formula.rs`: `usable(end)`
- `propagator/formula.rs`: `(_, Err(_)) => Adopted::Former,`
- `propagator/state.rs`: `x.len() >= rates.len()`
- `attitude/law.rs`: `axes.rate = axes.rate + none;`
- `ellipsoid.rs`: `if longitude < -3.0 { normalize_angle(longitude, 0.0) } else { longitude }`
- `geodetic.rs`: `Second { v: normalize_angle(longitude.v, 0.0), ..longitude }`
- `geodetic.rs`: `Second { v: again(longitude.v), ..longitude }`
- `propagator/joined.rs`: `partition_point(|p| p.0 <= date)`
- `propagator/joined.rs`: `if self.turned { Point { attitude: None, mass_rate: 0.0, ..there } }`
- `propagator/integrated.rs`: `{ self.common.attitude_alone(from.date, path)?; }`
- `propagator/integrated.rs`: `take_if(|_| leg.ahead)`
- `propagator/integrated.rs`: `self.free.stop = self.free.stop.or(stop);`
- `propagation/ode.rs`: `let (mut y, c) = if theta <= 0.5 {`
- `propagator/integrated.rs`: `self.dynamics.begins(&from, numbers.is_ok());`
- `dsst/osculating.rs`: `if let Some(all) = &mut self.all { let last`
- `propagation/mod.rs`: `for v in &mut slope[..3] { *v += 0.0; }`
- `propagation/mod.rs`: `lowest < LOW * LOW`
- `propagator/mean.rs`: `from.orbit().and_then(Orbit::of).and_then(|o| path(`
- `propagator/formula.rs`: `if F::TURNS {`
- `propagator/formula.rs`: `there.motion().ok_or(Error::Model(date))?;`

## PropagatorBuilder: 11

- `builders/propagating.rs`: `if self.impulses.is_empty() { Box::new(flight) }`
- `propagator/impelled.rs`: `w.detector.response.to(event.increasing) == Action::Continue`
- `builders/propagating.rs`: `d.set(f.values()[k]); f.set(k, d.value());`
- `dsst.rs`: `|| !argument::solvable(state[1], state[2], state[5])`
- `propagation/ode/methods.rs`: `k[13 + s] = run.slope`
- `dsst/osculating.rs`: `if begun && !turned { self.older = Some((self.from, last)); }`
- `dsst/osculating.rs`: `self.older = self.older.take().filter(|o| if self.forward { o.0 < from } else { o.0 > from });`
- `dsst/course.rs`: `self.lost |= !self.motion.renew(&points);`
- `dsst/observed.rs`: `let y = if y[5].is_nan() { [f64::NAN; 7] } else { y };`
- `builders/named.rs`: `f.central.relativity = other(f.mu).or(Some(f.mu));`
- `propagation/partials/beside.rs`: `motion.blind = true;`

## PropagatorData: 8

- `propagator/formula.rs`: `self.changed.push((after, state.clone(), before));`
- `propagation/observed.rs`: `End { inside: true, ..to }`
- `dsst/osculating.rs`: `if self.turned {`
- `propagator/formula.rs`: `return done;`
- `dsst.rs`: `e2 >= 0.9 || e2.sqrt() + reach >= 1.0`
- `propagator/formula.rs`: `matches!(self.theory(), Theory::Kepler(_))`
- `propagator/formula.rs`: `_ if own != date || !self.formula.reaches(date) => return Err(Error::Outside(date)),`
- `propagator/kept.rs`: `Some(short) => path(self.about, &y, Some(&slope)).map(|_| short.add_to(self.dated(date, near), &y)).ok_or(Erro`

## PropagatorEquations: 55

- `propagator/equations.rs`: `waited = 0;`
- `propagation/observed.rs`: `|| self.end < 0.0 && self.inner.renews(own)`
- `propagation/observed.rs`: `any(|x| x.is_nan()) || self.inner.goes_on()) {`
- `propagation/ode.rs`: `{ *sum += weight * k; }`
- `propagator/equations.rs`: `&& (self.see)(t, y, None, Turned::Still).is_err());`
- `propagation/observed.rs`: `(true, Some(watch)) = (self.inner.lacks_terms(), &self.watch)`
- `propagator/integrated.rs`: `common.mass_rates = D::NUMERICAL;`
- `propagator/integrated.rs`: `self.common.still.set(*why != Failure::NoForce);`
- `attitude/guidance.rs`: `if let From::Course(Course::Orbit(orbit), _) = self.from && !orbit.moves_to(self.date) { return None; }`
- `propagator/formula.rs`: `(!F::SEARCHES || place.is_some() && self.asked(end.date) == place)`
- `propagation/maneuvers.rs`: `_ => self.changes.insert(i, (date, on)) }`
- `propagation/mod.rs`: `!turned.attitude.q0.is_nan() || force.acceleration`
- `propagator/state.rs`: `acceleration: Vector3::ZERO, ..*s`
- `propagator/common.rs`: `if let Law::Turning(..) = self.law {`
- `attitude/table.rs`: `if date.since(self.start()).is_nan()`
- `attitude/moving.rs`: `&& a.norm() != 0.0`
- `propagator/formula.rs`: `if to.date == target && !self.formula.reaches(target)`
- `orbits/orbit.rs`: `x.iter().all(|x| *x != 0.0).then_some(`
- `propagator/formula.rs`: `|| s.position().norm_sq() > 1.0e60 && s.motion().is_none();`
- `propagation/mod.rs`: `if self.work.inside || self.work.failed {`
- `propagation/mod.rs`: `if !none && self.orbit(y, None).is_none() { return Fault::State; }`
- `propagation/mod.rs`: `if self.foreseen { Fault::State } else { Fault::Neither }`
- `propagation/mod.rs`: `self.unasked.map_or(self.variables.solved(), |fails| fails(date, std::array::from_fn(|i| y[i])))`
- `propagation/mod.rs`: `work.failed |= pushed.x.is_nan() && drag.refuses(date, ground.down().position(p), &ground.spin, &mut work.seas`
- `forces/mod.rs`: `Self::Light(light) => light.fails(s),`
- `forces/mod.rs`: `atmosphere.refuses(ground.earth, ellipsoid, s.date, ground.down().position(s.p), &ground.spin, seasons),`
- `propagator/equations.rs`: `if !self.still { (self.see)(t, y, None, Turned::Whole)?; }`
- `propagation/observed/load.rs`: `loaded.ready = Some(loaded.slope(0.0, &y));`
- `propagation/mod.rs`: `return if turned { Fault::Force } else { Fault::State };`
- `attitude/law.rs`: `.filter(|q| !q.q0.is_nan() || span(seen))?`
- `propagation/mod.rs`: `none && !self.refused(y) && self.turns_nowhere(date, y)`
- `propagator/common.rs`: `world.ephemeris.filter(|_| !self.date.0.is_nan())?`
- `attitude/moving.rs`: `across.norm() != 0.0 && across.normalize().cross(a).norm() != 0.0`
- `attitude/law.rs`: `.filter(|m| !m.rotation.q0.is_nan() || span([body.position - s.position, *sky]))?`
- `lof.rs`: `square != 0.0 && (square != f64::INFINITY || across.iter().any(|x| x.is_infinite()))`
- `propagation/mod.rs`: `&& (self.refused(y) || self.fails_nowhere(date, y))`
- `orbits/orbit.rs`: `Variables::Keplerian(Anomaly::Mean) if self.values[1] > 1.0 && self.position.x.is_nan() =>`
- `propagation/mod.rs`: `let Some((met, response)) = response else { self.ends(Fault::Force); return`
- `attitude/guidance.rs`: `if self.date.0.is_nan() { return None; }`
- `propagation/mod.rs`: `Some(Fault::Force) => self.variables != Variables::Cartesian, _ => false`
- `propagation/mod.rs`: `None if self.left_range && !self.work.inside => Failure::Singular,`
- `propagation/sunlight.rs`: `&& !satellite.norm().value().is_nan()`
- `propagation/mod.rs`: `if slope[3..6].iter().any(|a| !a.is_finite()) { slope[..6].fill(f64::NAN); }`
- `propagation/mod.rs`: `self.foreseen || self.fault == Some(Fault::Neither)`
- `attitude/moving.rs`: `(v.norm() != 0.0).then(|| v.normalize())`
- `lof.rs`: `a.0 != [0.0; 3] && square != 0.0`
- `propagation/mod.rs`: `Orbit::new(self.variables, std::array::from_fn(|i| y[i]), self.forces.mu).is_none()`
- `propagation/events.rs`: `if track.is_lost() { return Err(Lost(to.0)); }`
- `propagator/formula.rs`: `let date = own;`
- `propagation/mod.rs`: `if none && self.variables.solved() && y[..6].iter().any(|y| y.is_nan())`
- `propagation/maneuvers.rs`: `law.has_no_axes(q)) && !y.iter().any(|y| y.is_nan());`
- `attitude/law.rs`: `both(directions, s, sun, ellipsoid, earth.rotation).is_some_and(span)`
- `propagation/observed.rs`: `if self.failed.is_some() || self.watch.as_ref().is_some_and(|w| w.look.broken().is_some()) {`
- `dsst/osculating.rs`: `if let (true, Some(all)) = (self.kept,`
- `events/lookout.rs`: `self.detectors[k].measure.shifts() && !s.numbers_shift()`

## PropagatorEvent: 46

- `propagator/kept.rs`: `recording.ready(span[0].since(start), t);`
- `propagation/ode.rs`: `find_from(near.unwrap_or(self.near), t)`
- `propagator/formula.rs`: `watch.look.restart(new.date);`
- `propagator/events.rs`: `detector: k, state: &told,`
- `events/lookout.rs`: `l.restart(self.target >= date)`
- `propagator/formula.rs`: `if end.date == target && self.formula.reaches(target)`
- `propagator/integrated.rs`: `norm_sq() > FAR * FAR`
- `dsst.rs`: `e2 >= 0.9 || e2.sqrt() + reach >= 1.0`
- `propagation/observed.rs`: `(!slope[..P::CONTROLLED].iter().any(|x| x.is_nan()) || self.inner.goes_on())`
- `propagation/observed.rs`: `if let Some(watch) = &mut self.watch { watch.look.restart(self.start.shifted(t)); }`
- `propagation/observed.rs`: `Some(new) => (new.date.since(self.start),`
- `events/flying.rs`: `o.acceleration()?; Some(Place::from(&o))`
- `propagator/formula.rs`: `self.changed.push((after, state.clone(), before));`
- `propagator/formula.rs`: `{ _ = self.of.follow(after, &state, before); }`
- `propagator/formula.rs`: `{ After::Start } else { After::Numbers }`
- `propagator/events.rs`: `self.look.broken().map_or(Ok(()), |date| Err(Error::Event(date)))`
- `events/scene.rs`: `(_, None) if is_fall(p, v) => None,`
- `propagator/formula.rs`: `failed.or_else(|| watch.look.broken().map(Error::Event))`
- `propagator/events.rs`: `if let Effect::Add { .. } = effect { &told } else { state }`
- `propagator/events.rs`: `if let Effect::Add { .. } = effect { &told } else { state }`
- `events/live.rs`: `let moved = orbit.later(dt);`
- `propagator/events.rs`: `Answer::Change(Effect::Restart) => None,`
- `propagator/formula.rs`: `let own = self.formula.dated(date, &memory);`
- `propagation/observed.rs`: `self.inner.is_over() || self.failed.is_some()`
- `propagation/observed.rs`: `if self.inner.is_over() || self.watch`
- `propagator/formula.rs`: `let end = self.again(end, place)?;`
- `propagator/formula.rs`: `self.again(end, place)?`
- `propagator/formula.rs`: `if to.date == target && !self.formula.reaches(target)`
- `propagation/events.rs`: `if !at.0.serves(pending.t) { track.give_up(&at); return Err(Lost(at.0)); }`
- `events/measures.rs`: `if b.x.is_nan() { b.x } else { s.known((s.here() - o).angle(b - o) - angle) }`
- `propagation/observed.rs`: `(self.inner.gives_state(own) ||`
- `propagation/events.rs`: `if self.pending.is_some_and(|p| self.before(p.t, at.0)) { return Err(Lost(at.0)); }`
- `dsst/osculating.rs`: `self.some.take().map(|s| s.0).or(all)`
- `propagation/observed.rs`: `if s.velocity().x.is_nan() { Err(Error::Model(s.date)) } else { Ok(s) }`
- `orbits/orbit.rs`: `if p == Vector3::ZERO && !(a.scale(p.norm_sq()).norm() < mu * 1e-9) { return None; }`
- `propagation/ode.rs`: `if let Some(last) = self.pieces.last_mut() { last.1 = end; }`
- `propagation/observed.rs`: `is_none_or(|step| !step.is_point())`
- `propagation/mod.rs`: `self.left_range |= self.watchers.iter().flatten().any(Watching::broken);`
- `dsst/observed.rs`: `averaged.short_periods_of(&[(from, mean, mass)], |_| x);`
- `propagator/formula.rs`: `if self.is_lost() { return Action::Stop; }`
- `dsst/osculating.rs`: `if from != self.from { (self.from, self.before)`
- `propagation/observed.rs`: `self.inner.gives_state(own)`
- `propagation/observed.rs`: `show(if any { Turned::Whole } else { Turned::Still })`
- `events/scene.rs`: `o.angle_alone(kind)).unwrap_or_else(|| self.fail());`
- `propagation/events.rs`: `let start = whole.as_ref().unwrap_or(&from);`
- `propagation/events.rs`: `queue.clear();`

## PropagatorMatrices: 13

- `propagator/equations.rs`: `Companion::Matrix(name) if **name == *wanted.name =>`
- `propagator/mean.rs`: `is_some_and(|c| c.len() > 6)`
- `dsst/course.rs`: `averaged.keep_reach(reach);`
- `dsst.rs`: `|| self.zonal.as_ref().is_some_and(|z| z.powers > z.reach)`
- `propagator/integrated.rs`: `self.dynamics.looks(&first)?;`
- `propagation/mod.rs`: `(self.guide.is_some() || self.work.inside)`
- `gnss/partials.rs`: `has_orbit(&state, &found, frame, earth, date.shifted(dt)).then_some(state.map(Triple))`
- `propagator/formula.rs`: `self.former = before.filter(|_| taken.is_err());`
- `propagation/maneuvers.rs`: `{ let q = self.to_earth_fixed(m.earth, date, work).rotation; law.rotation_with_rate(p, v, [&|| q; 2]) }`
- `propagator/mean.rs`: `let equations = made(&mut equations, self.forces, mean.date, &first, mean.mass);`
- `propagator/mean.rs`: `terms.partials_for(mean.date, &here, now.as_deref())`
- `dsst/osculating.rs`: `else { return (sum, false) };`
- `events/flying.rs`: `if !attitude.is_defined(p, v) { return None; }`

## RinexWriter: 2

- `gnss/writer.rs`: `Self::Beidou => Scale::Beidou.offset_from_tai(date)`
- `gnss/navigation_writer.rs`: `.any(|d| d.0.is_nan())`

## SeveralEstimation: 18

- `estimation/timings.rs`: `find(|b| fit && same(b))`
- `estimation/timings.rs`: `find(|b| fit && same(b))`
- `estimation/timings.rs`: `position(|b| b.satellite == satellite && b.burner == burner)`
- `events/driven.rs`: `for d in all.iter_mut() { d.put(other, moved); }`
- `events/driven.rs`: `for i in 0..all.len() { Self::set_one(all, i, limit, value); }`
- `estimation/filter.rs`: `for (k, s) in sought.iter().enumerate() { timings.set(k, s.model.parameters, &places.coefficients(k, &start));`
- `estimation/several.rs`: `if own > 0 { each(k) } else { Vec::new() }`
- `estimation/batch.rs`: `e.columns[i][last] += weight`
- `estimation/batch.rs`: `unknowns, sought[0].start,`
- `estimation/filter.rs`: `{ row[p.column] = e`
- `estimation/filter.rs`: `iter().zip(&pictures[k].columns) {`
- `estimation/filter.rs`: `if self.in_blocks { dot_in_pieces } else { dot }`
- `estimation/filter.rs`: `&transposed(covariance), dot_in_pieces`
- `estimation/filter.rs`: `&transposed(sight), dot_in_pieces`
- `estimation/filter.rs`: `after(&o.noise, self.dates.len() - 1)`
- `estimation/unscented.rs`: `&transposed(difference), dot_in_pieces`
- `estimation/several.rs`: `row[first + j] = c[i][j]`
- `math/matrix.rs`: `any(|d| d.abs() <= threshold) { return false; }`

## ShortPeriod: 1

- `propagation/field/ode.rs`: `let t = part * i as f64 + start; (t, self.at(t))`

## Signal: 1

- `tests/replay/calls/signals.rs`: `tree.position(self.frame, to, date, p) })`

## Sp3: 9

- `sp3/write.rs`: `NO_SATELLITE => f64::NAN`
- `sp3/splice.rs`: `if let Some(i) = common`
- `sp3/splice.rs`: `a.max(b)`
- `sp3/splice.rs`: `overlap = start`
- `sp3/splice.rs`: `0.001 * self.interval`
- `sp3/splice.rs`: `s.start..s.end - drop`
- `sp3/splice.rs`: `if *bases == self.header.bases { 0 }`
- `sp3/splice.rs`: `all.header.epochs -= drop as usize;`
- `sp3.rs`: `"FIT" | "EST" | "BHN" => OrbitType::Fit`

## StepHandler: 3

- `propagation/observed.rs`: `if self.cut { self.show(End { t: done.t, y: done.y, slope: done.slope, inside: self.within() }); }`
- `propagation/observed.rs`: `self.cut = action == Action::Stop;`
- `propagation/observed.rs`: `if self.inner.is_over() || self.watch`

## Stored: 4

- `stored.rs`: `first.since(date) > self.interpolator.threshold`
- `stored.rs`: `parts[i] = part;`
- `propagation/ode.rs`: `let mut i = near;`
- `orbits/orbit.rs`: `if is_fall(p, v) { return None; } let mut values`

## Tessellation: 1

- `tessellation/mesh.rs`: `i16::try_from(index[1]).is_err()`

## Tides: 1

- `tides/ocean.rs`: `if *start + *len == i => *len += 1`

## Tle: 1

- `tle/deep.rs`: `-0.95489237761529999`

## Together: 2

- `propagator/integrated.rs`: `slope[5] = orbit.angle(kind)?.1;`
- `propagator/together.rs`: `step.of_numbers(inside.date,`

## Utilities: 2

- `ellipsoid/loxodrome.rs`: `.clamp(-FRAC_PI_2, FRAC_PI_2)`
- `propagation/normalization.rs`: `if factor < f64::MIN_POSITIVE { return None; }`
