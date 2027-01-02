//! Detectors at work: measures together with what they remember during one propagation.
use super::scene::{Frame, Place, Sky, View};
use super::{Interval, Measure, Turn};
use crate::magnetic::{Field, FieldWork};
use crate::analytical::flight::State;
use crate::math::{fast, roots, Vector3};
use crate::orbits::{cartesian, mean_motion, Anomaly, Elements};
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch, Scale};
use std::f64::consts::PI;

/// What a filter makes of a value.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Shape { Unset, Same, Opposite, Negative, Positive }

impl Shape {
    fn of(self, g: f64) -> f64 {
        match self {
            // Orekit takes NaN for 0 here, which can keep it from ever starting
            Self::Unset => if g.is_nan() { g } else { 0.0 },
            Self::Same => g,
            Self::Opposite => -g,
            Self::Negative => fast::min(-f64::MIN_POSITIVE, fast::min(-g, g)),
            Self::Positive => fast::max(f64::MIN_POSITIVE, fast::max(-g, g)),
        }
    }

    /// The next one so that only crossings of one direction are left. A search backward sees the opposite direction.
    pub(crate) fn for_slope(self, g: f64, increasing: bool, forward: bool) -> Self {
        use Shape::*;
        let up = increasing == forward;
        match self {
            Unset if g > 0.0 => if !increasing { if forward { Positive } else { Opposite } } else if forward { Same } else { Positive },
            Unset if g < 0.0 => if !increasing { if forward { Same } else { Negative } } else if forward { Negative } else { Opposite },
            Same if up && g <= 0.0 => Positive,
            Opposite if up && g <= 0.0 => Negative,
            Negative if up && g >= 0.0 => Same,
            Positive if up && g >= 0.0 => Opposite,
            Same if !up && g >= 0.0 => Negative,
            Opposite if !up && g >= 0.0 => Positive,
            Negative if !up && g <= 0.0 => Opposite,
            Positive if !up && g <= 0.0 => Same,
            _ => self,
        }
    }

    /// The next one so that crossings are only left while enabled; `before` is the value just before the present date.
    pub fn for_state(self, before: f64, enabled: bool) -> Self {
        use Shape::*;
        let up = before >= 0.0;
        match (enabled, self) {
            (true, Unset) => Same,
            (true, Negative) => if up { Opposite } else { Same },
            (true, Positive) => if up { Same } else { Opposite },
            (false, Unset) => Positive,
            (false, Same) => if up { Positive } else { Negative },
            (false, Opposite) => if up { Negative } else { Positive },
            _ => self,
        }
    }
}

/// How many changes Orekit remembers.
const PLACES: usize = 100;

/// Which shape was used from which date on. Like Orekit, it forgets all but the latest hundred.
pub(crate) struct History {
    pub(crate) forward: bool,
    latest: Option<Epoch>,
    changes: std::collections::VecDeque<(Option<Epoch>, Shape)>,
    /// The shape used last, if that was for a rough value. When the true value at the same date follows, it must have the same shape: Orekit
    /// asks only once, and after a restart it may answer differently the second time.
    guessed: Option<(Epoch, Shape)>,
    /// Whether it is asked at an event as if the propagation went forward, though it goes backward, see [`Live::stand_still`].
    reversed: bool,
}

impl History {
    pub(crate) fn new(forward: bool) -> Self { Self { forward, latest: None, changes: [(None, Shape::Unset)].into(), guessed: None, reversed: false } }
    pub(crate) fn current(&self) -> Shape { self.changes.back().map_or(Shape::Unset, |c| c.1) }

    fn apply(&mut self, date: Epoch, g: f64, rough: bool, next: impl FnOnce(Shape) -> Shape) -> f64 {
        let shape = self.guessed.take().filter(|&(t, _)| t == date && !rough).map_or_else(|| self.shape(date, next), |(_, shape)| shape);
        if rough { self.guessed = Some((date, shape)); }
        shape.of(g)
    }

    pub(crate) fn shape(&mut self, date: Epoch, next: impl FnOnce(Shape) -> Shape) -> Shape {
        if self.reversed { return self.shape_from_behind(date, next); }
        let before = |a: Epoch, b: Epoch| if self.forward { a < b } else { b < a };
        if self.latest.is_none_or(|t| before(t, date)) {
            let shape = next(self.current());
            if shape != self.current() {
                self.changes.push_back((self.latest, shape));
                if self.changes.len() > PLACES { self.changes.pop_front(); }
            }
            self.latest = Some(date);
            return shape;
        }
        // before the oldest change that is remembered its shape still holds
        let known = self.changes.iter().rev().find(|c| c.0.is_none_or(|t| !before(date, t))).or(self.changes.front());
        known.map_or(Shape::Unset, |c| c.1)
    }

    /// The value just before `date`, which must not be asked for again: `before` is replaced by `g` if the date is new.
    fn passed(&self, before: &mut f64, date: Epoch, g: f64) -> f64 {
        if before.is_nan() { *before = g; }
        let new = self.latest.is_none_or(|t| if self.forward { t < date } else { date < t });
        let last = *before;
        if new { *before = g; }
        last
    }

    /// The shape while events count or do not.
    pub(crate) fn enabled(&mut self, before: &mut f64, date: Epoch, g: f64, enabled: bool) -> Shape {
        let last = self.passed(before, date, g);
        self.shape(date, |shape| shape.for_state(last, enabled))
    }

    /// The next date counts as new, whatever it is.
    pub(crate) fn restart(&mut self) { (self.latest, self.reversed) = (None, false); }

    /// The same, perhaps in the other direction. Orekit then goes on at the other end of its list, where the places without a change have the date before all others.
    pub(crate) fn restart_towards(&mut self, forward: bool) {
        self.restart();
        if forward == self.forward { return; }
        let first = if self.forward { FieldEpoch::<f64>::PAST_INFINITY } else { FieldEpoch::FUTURE_INFINITY }.date;
        for change in &mut self.changes { change.0.get_or_insert(first); }
        self.changes.make_contiguous().reverse();
        self.changes.resize(PLACES, (Some(first), Shape::Unset));
        self.forward = forward;
    }

    /// The same at an event of a propagation backward for a filter that takes it for one forward. It then goes on from the oldest change that it remembers, or from none,
    /// and forgets the present one instead of that.
    fn shape_from_behind(&mut self, date: Epoch, next: impl FnOnce(Shape) -> Shape) -> Shape {
        if self.latest.is_none() {
            while self.changes.len() < PLACES { self.changes.push_front((None, Shape::Unset)); }
            let shape = next(self.changes[0].1);
            if shape != self.changes[0].1 {
                self.changes.pop_back();
                self.changes.push_front((Some(Epoch::PAST_INFINITY), shape));
            }
            self.latest = Some(date);
            return shape;
        }
        let known = self.changes.iter().find(|c| c.0.is_some_and(|t| t <= date)).or(self.changes.back());
        known.map_or(Shape::Unset, |c| c.1)
    }
}

/// Unrolls an angle so that its distance from a target crosses zero only there (`PositionAngleDetector`).
#[derive(Clone, Copy)]
struct Unrolled { target: f64, sign: f64, r0: f64, r1: f64, t0: Epoch }

enum Memory {
    Nothing,
    /// Index of the date closest to the latest one asked for.
    Dates(usize),
    Slope(History),
    /// The history and the latest value.
    Enabled(History, f64),
    /// Each with the date from which it is used, or up to which for a search backward.
    Angle(Vec<(Option<Epoch>, Unrolled)>),
    /// The field of one year.
    Magnetic(Option<(i32, Field)>, FieldWork),
}

/// A measure in use.
pub(super) struct Live<'a> { pub measure: &'a Measure, forward: bool, memory: Memory, pub parts: Vec<Live<'a>> }

impl<'a> Live<'a> {
    /// `start` is the satellite at the start of the propagation, which position angles need.
    pub fn new(measure: &'a Measure, forward: bool, start: Option<&View>) -> Self {
        let part = |m: &'a Measure| Self::new(m, forward, start);
        let (memory, parts) = match measure {
            Measure::Not(m) => (Memory::Nothing, vec![part(m)]),
            Measure::All(m) | Measure::Any(m) => (Memory::Nothing, m.iter().map(part).collect()),
            Measure::Shifted { of, .. } => (Memory::Nothing, vec![part(of)]),
            Measure::Slope { of, .. } => (Memory::Slope(History::new(forward)), vec![part(of)]),
            Measure::Enabled { of, when } => (Memory::Enabled(History::new(forward), f64::NAN), vec![part(of), part(when)]),
            Measure::LongitudeCrossing(_) => (Memory::Enabled(History::new(forward), f64::NAN), Vec::new()),
            Measure::Dates(dates) => (Memory::Dates(dates.first), Vec::new()),
            Measure::Angle(turn) => (Memory::Angle(start.map(|s| (None, Unrolled::new(s, turn, 1.0))).into_iter().collect()), Vec::new()),
            Measure::Magnetic { .. } => (Memory::Magnetic(None, FieldWork::default()), Vec::new()),
            _ => (Memory::Nothing, Vec::new()),
        };
        Self { measure, forward, memory, parts }
    }

    /// If the view is rough, NaN means that the sign is not certain, and nothing is remembered then.
    pub fn value(&mut self, s: &View) -> f64 {
        let unsure = |g: f64| s.rough && g.is_nan();
        let mut part = |k: usize, s: &View| self.parts.get_mut(k).map_or(f64::NAN, |p| p.value(s));
        match (self.measure, &mut self.memory) {
            (Measure::Not(_), _) => -part(0, s),
            (Measure::All(m), _) => (1..m.len()).fold(part(0, s), |g, k| fast::min(g, part(k, s))),
            (Measure::Any(m), _) => (1..m.len()).fold(part(0, s), |g, k| fast::max(g, part(k, s))),
            (Measure::Shifted { increasing, decreasing, .. }, _) => {
                let [up, down] = [-increasing, -decreasing];
                let (a, b) = (s.shifted(up, |s| part(0, s)), s.shifted(down, |s| part(0, s)));
                if up >= down { fast::max(a, b) } else { fast::min(a, b) }
            }
            (Measure::Slope { increasing, .. }, Memory::Slope(history)) => {
                let g = part(0, s);
                if unsure(g) { return g; }
                history.apply(s.date, g, s.rough, |shape| shape.for_slope(g, *increasing, self.forward))
            }
            (Measure::Enabled { .. }, Memory::Enabled(history, before)) => {
                let g = part(0, s);
                let when = part(1, s);
                if unsure(g) || unsure(when) { return f64::NAN; }
                filtered(history, before, s.date, g, s.rough, when > 0.0)
            }
            (Measure::LongitudeCrossing(longitude), Memory::Enabled(history, before)) => {
                let g = Measure::Longitude(*longitude).at(s);
                if unsure(g) || s.rough && (g.abs() - 0.5 * PI).abs() < Measure::DOUBT { return f64::NAN; }
                filtered(history, before, s.date, g, s.rough, g.abs() < 0.5 * PI)
            }
            (Measure::Dates(dates), Memory::Dates(k)) => dates.value(s.date, k),
            (Measure::Angle(_), _) if s.rough => f64::NAN,
            (Measure::Angle(turn), Memory::Angle(spans)) => {
                let raw = s.angle(turn.angle, turn.kind);
                let known = spans.iter().rev().find(|p| p.0.is_none_or(|t| if self.forward { t <= s.date } else { s.date < t }));
                let Some(mut used) = known.map(|p| p.1) else { return f64::NAN };
                let mut delta = used.delta(raw, s.date);
                while delta.abs() >= 3.5 {
                    let Some(date) = used.handover(s, turn, delta) else { return s.fail() };
                    used = Unrolled::new(s, turn, delta);
                    delta = used.delta(raw, s.date);
                    let k = spans.partition_point(|p| p.0.is_none_or(|t| if self.forward { t < date } else { date < t }));
                    if spans.get(k).is_some_and(|p| p.0 == Some(date)) { spans[k].1 = used; } else { spans.insert(k, (Some(date), used)); }
                }
                delta
            }
            (Measure::Magnetic { .. }, _) if s.rough => f64::NAN,
            (Measure::Magnetic { model, below, limit }, Memory::Magnetic(known, work)) => {
                let year = Scale::Utc(&s.scene.earth.utc).to_date_time(s.date).date.year;
                if known.as_ref().is_none_or(|k| k.0 != year) {
                    let Some(field) = s.scene.magnetic.get(*model).copied().flatten().and_then(|m| m.at(year.into())) else { return s.fail() };
                    *known = Some((year, field));
                }
                let Some((_, field)) = known else { return s.fail() };
                let mut point = s.scene.ellipsoid.geodetic(s.position(Frame::Itrf));
                if *below { point.altitude = 0.0; }
                field.at(&point, work).total - limit
            }
            (measure, _) => measure.at(s),
        }
    }

    /// After an event that changed the motion: filters forget the date and value from which they go on, but not what they did. Those that ask for a condition also look
    /// where the target lies from the new state, which is behind if the handler gave a state after it.
    pub fn restart(&mut self, forward: bool) {
        if let Memory::Enabled(history, before) = &mut self.memory { history.restart_towards(forward); *before = f64::NAN; }
        for p in &mut self.parts { p.restart(forward); }
    }

    /// Before Orekit looks at an event with derivatives. It then has the detectors start as for a propagation from the event to its own date, which these filters take for one forward.
    pub fn stand_still(&mut self) {
        if let Memory::Enabled(history, before) = &mut self.memory { (history.latest, *before, history.reversed) = (None, f64::NAN, !history.forward); }
        for p in &mut self.parts { p.stand_still(); }
    }

    /// The date and direction that the handler of the innermost filtered detector is told.
    pub fn told(&self, date: Epoch, increasing: bool) -> (Epoch, bool) {
        let (dt, increasing) = self.passed_on(increasing);
        let date = dt.map_or(date, |dt| date.shifted(dt));
        self.inner().map_or((date, increasing), |p| p.told(date, increasing))
    }

    /// The state from which that handler makes a new one. If the date is shifted, so is the state, and the propagation goes on from there.
    pub fn told_state(&self, state: State, increasing: bool) -> Option<State> {
        Some(self.told_as(state, increasing, &|s, dt| Some(State { date: s.date.shifted(dt), orbit: s.orbit.shifted(dt)?, ..*s }))?.0)
    }
    /// The same for any states that can be shifted, with the direction.
    pub fn told_as<S>(&self, state: S, increasing: bool, shifted: &dyn Fn(&S, f64) -> Option<S>) -> Option<(S, bool)> {
        let (dt, increasing) = self.passed_on(increasing);
        let state = match dt { Some(dt) => shifted(&state, dt)?, None => state };
        match self.inner() { Some(p) => p.told_as(state, increasing, shifted), None => Some((state, increasing)) }
    }

    /// The detector whose handler is asked by the one of this filter.
    fn inner(&self) -> Option<&Self> {
        matches!(self.measure, Measure::Slope { .. } | Measure::Enabled { .. } | Measure::Shifted { .. }).then(|| self.parts.first()).flatten()
    }

    /// By how much a filter shifts the state for the handler of its detector, and the direction it gives.
    fn passed_on(&self, increasing: bool) -> (Option<f64>, bool) {
        match (self.measure, &self.memory) {
            (Measure::Slope { increasing, .. }, _) => (None, *increasing),
            (Measure::Enabled { .. }, Memory::Enabled(history, _)) => (None, (history.current() == Shape::Same) == increasing),
            (Measure::Shifted { increasing: up, decreasing: down, keep_date: false, .. }, _) => (Some(if increasing { -up } else { -down }), increasing),
            _ => (None, increasing),
        }
    }
}

fn filtered(history: &mut History, before: &mut f64, date: Epoch, g: f64, rough: bool, enabled: bool) -> f64 {
    let last = history.passed(before, date, g);
    history.apply(date, g, rough, |shape| shape.for_state(last, enabled))
}

impl Unrolled {
    fn new(s: &View, turn: &Turn, sign: f64) -> Self {
        let r0 = s.angle(turn.angle, turn.kind);
        let target = fast::normalize_angle(turn.value, r0);
        Self { target, sign: 1f64.copysign((r0 - target) * sign), r0, r1: s.mean_motion(), t0: s.date }
    }

    fn delta(&self, raw: f64, date: Epoch) -> f64 {
        let linear = self.r0 + self.r1 * date.since(self.t0);
        self.sign * (fast::normalize_angle(raw, linear) - self.target)
    }

    /// When the distance from the target, now `delta`, is half a turn.
    fn handover(&self, s: &View, turn: &Turn, delta: f64) -> Option<Epoch> {
        let (period, offset) = (s.period(), PI.copysign(delta));
        let (low, high) = if (delta - offset) * self.sign >= 0.0 { (-period, 0.0) } else { (0.0, period) };
        let f = |dt: f64| s.shifted(dt, |s| self.delta(s.angle(turn.angle, turn.kind), s.date)) - offset;
        roots::solve(f, low, high, turn.threshold, turn.max_calls).map(|dt| s.date.shifted(dt))
    }
}

impl View<'_> {
    /// Looks at the satellite as it would be `dt` seconds later on a Keplerian orbit.
    fn shifted<T>(&self, dt: f64, look: impl FnOnce(&View) -> T) -> T {
        let date = self.date.shifted(dt);
        let sky = Sky::new(date);
        if let Some(orbit) = self.whole {
            let moved = orbit.later(dt);
            let at = moved.as_ref().map_or_else(|| { self.fail(); Place::NOWHERE }, Place::from);
            return look(&View { sky: &sky, date, at, whole: moved.as_ref().filter(|o| o.is_whole()), ..*self });
        }
        let orbit = self.at.orbit.map(|k| k.shifted_by_number(self.mu, dt));
        let moved = match orbit { Some(k) => Some(k.position_velocity(self.mu)), None => cartesian::shifted(self.at.p, self.at.v, self.mu, dt) };
        let (p, v) = moved.unwrap_or_else(|| { let nan = self.fail(); let nan = Vector3::new(nan, nan, nan); (nan, nan) });
        look(&View { sky: &sky, date, at: Place { p, v, a: orbit.map(|k| k.a), orbit, paired: None }, alone: None, ..*self })
    }
}

impl Interval {
    pub(super) fn needs_orbit(&self) -> bool {
        match self {
            Self::Apside(_) | Self::Elevation { .. } => true,
            Self::Shortest(all) => all.iter().any(Self::needs_orbit),
            _ => false,
        }
    }

    pub(super) fn at(&self, s: &View, forward: bool) -> f64 {
        match self {
            Self::Constant(limit) => *limit,
            Self::Period { limit, share } => { let p = s.period(); if p.is_finite() { fast::min(*limit, share * p) } else { *limit } }
            Self::Dates { dates, gap } => {
                let next = if forward { dates.iter().find(|&&d| s.date < d) } else { dates.iter().rev().find(|&&d| d < s.date) };
                next.map_or(f64::INFINITY, |d| d.since(s.date).abs()) + gap / 2.0
            }
            Self::Apside(which) => {
                use super::{intervals::{since_apoapsis, since_periapsis}, Apside};
                use std::f64::consts::{PI, TAU};
                // both come from the Keplerian elements, whose axis may be rounded differently from that of other elements
                let kepler = s.whole.map(|o| o.convert(Variables::Keplerian(Anomaly::Mean)));
                let (mean, n) = match kepler {
                    Some(o) => o.and_then(|o| Some((o.angle(Anomaly::Mean)?.0, mean_motion(o.values[0], s.mu)))).unwrap_or_else(|| (s.fail(), f64::NAN)),
                    None => (s.angle(super::Angle::Anomaly, Anomaly::Mean), s.mean_motion()),
                };
                let peri = || if forward { (TAU - fast::normalize_angle(mean, PI)) / n } else { since_periapsis(mean, n) };
                let apo = || if forward { (TAU + PI - fast::normalize_angle(mean, TAU)) / n } else { since_apoapsis(mean, n) };
                match which { Apside::Either => fast::min(peri(), apo()), Apside::Periapsis => peri(), Apside::Apoapsis => apo() }
            }
            Self::Elevation { station, lower, upper, fine } => {
                let elevation = s.station(station).elevation(s.at.p);
                if elevation <= *lower || elevation >= *upper {
                    let spin = s.station_rate(station);
                    let (a, e) = s.shape();
                    let rp = a * (1.0 - e);
                    let vp = (s.mu * (1.0 + e) / rp).sqrt();
                    let delta = if elevation <= *lower { lower - elevation } else { elevation - upper };
                    fast::max(*fine, delta / (spin + vp / rp))
                } else { *fine }
            }
            Self::Shortest(all) => all.iter().fold(f64::INFINITY, |a, i| fast::min(a, i.at(s, forward))),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Zeros become the smallest number of the wanted sign, and count as positive.
    #[test]
    fn shapes_of_zeros() {
        assert_eq!([Shape::Negative, Shape::Positive].map(|s| s.of(0.0)), [-f64::MIN_POSITIVE, f64::MIN_POSITIVE]);
        let after = |shape: Shape, enabled| [-1.0, 0.0, 1.0].map(|before| shape.for_state(before, enabled));
        assert_eq!(after(Shape::Negative, true), [Shape::Same, Shape::Opposite, Shape::Opposite]);
        assert_eq!(after(Shape::Same, false), [Shape::Negative, Shape::Positive, Shape::Positive]);
    }

    /// Asked again for the same date, a history keeps the value from before it.
    #[test]
    fn the_value_before_a_date() {
        for forward in [true, false] {
            let (mut history, mut before) = (History::new(forward), f64::NAN);
            let at = |t: f64| Epoch::J2000.shifted(if forward { t } else { -t });
            history.enabled(&mut before, at(0.0), 1.0, true);
            assert_eq!(before, 1.0);
            history.enabled(&mut before, at(0.0), 2.0, true);
            assert_eq!(before, 1.0);
            history.enabled(&mut before, at(5.0), 3.0, true);
            assert_eq!(before, 3.0);
        }
    }

    /// The true value at the date of a rough one has the same shape, whatever it would be now.
    #[test]
    fn a_guess_holds_for_its_date_only() {
        let (mut history, at) = (History::new(true), |t: f64| Epoch::J2000.shifted(t));
        assert_eq!(history.apply(at(1.0), 2.0, true, |_| Shape::Same), 2.0);
        assert_eq!(history.apply(at(1.0), 2.0, false, |_| unreachable!()), 2.0);
        assert_eq!(history.apply(at(2.0), 2.0, true, |_| Shape::Opposite), -2.0);
        assert_eq!(history.apply(at(3.0), 2.0, false, |_| Shape::Same), 2.0);
    }

    /// From behind, a history goes on from the oldest change that it remembers.
    #[test]
    fn the_oldest_change_comes_first() {
        let (mut history, at) = (History::new(true), |t: f64| Epoch::J2000.shifted(t));
        for k in 0..150 { history.shape(at(k as f64), |_| if k % 2 == 0 { Shape::Same } else { Shape::Opposite }); }
        let [first, second] = [0, 1].map(|k| history.changes[k].1);
        assert_ne!(first, second);
        history.restart();
        assert_eq!(history.shape_from_behind(at(-5.0), |shape| { assert_eq!(shape, first); shape }), first);
    }
}
