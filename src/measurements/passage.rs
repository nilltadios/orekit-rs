//! Where a signal was on its way, for corrections that need it.
use super::partials::{value, Moment, Orbit, Place, V};
use super::{Kind, Observer, Satellite, Signal};
use crate::errors::Error;
use crate::frames::Earth;
use crate::math::Vector3;
use crate::time::Epoch;

/// One end of a way of a signal.
#[derive(Clone, Copy)]
pub(crate) struct End { pub date: Epoch, pub position: Vector3, pub velocity: Vector3 }

impl End {
    pub fn of(s: &Satellite) -> Self { Self { date: s.date, position: s.position, velocity: s.velocity } }
    pub fn new(date: Epoch, (position, velocity): (Vector3, Vector3)) -> Self { Self { date, position, velocity } }
    pub fn values(date: Epoch, (p, v): (V<0>, V<0>)) -> Self { Self::new(date, (value(p), value(v))) }
}

/// When a signal was where, found without derivatives or with them, which is rounded differently.
#[derive(Clone, Copy)]
pub(crate) struct Passage {
    /// From the state of the satellite to when it sent or returned the signal (s), in two parts as in Orekit.
    pub steps: [f64; 2],
    /// Of all ends of the ways, the first one first. Those of the satellite are the dates of its moved state.
    pub dates: [Epoch; 5],
    pub with_derivatives: bool,
}

impl Passage {
    pub fn new<const N: usize>(step: f64, ends: [Epoch; N], with_derivatives: bool) -> Self {
        Self { steps: [step, 0.0], dates: std::array::from_fn(|i| ends[i.min(N - 1)]), with_derivatives }
    }

    /// See [`Signal::turn_around`], which gives the four times.
    pub fn turn_around(satellite: &Satellite, date: Epoch, late: f64, [down, up, out, start]: [f64; 4], with_derivatives: bool) -> Self {
        let dt = late - down;
        let first = satellite.date.shifted(dt - up - out);
        Self { steps: [dt, -up], dates: [first.shifted(-start), first, date.shifted(-(down + up)), satellite.date.shifted(dt), date], with_derivatives }
    }

    /// The satellite when it sent or returned the signal.
    pub fn satellite<'a>(&self, given: &Satellite<'a>) -> Result<Satellite<'a>, Error> {
        let there = given.after(self.steps[0])?;
        if self.steps[1] == 0.0 { Ok(there) } else { there.after(self.steps[1]) }
    }
}

/// The passage of the signal of a measurement at `date`, without derivatives.
pub(crate) fn passage(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Result<Passage, Error> {
    let measured = date;
    let date = if let Kind::OneWay(_) = kind { measured } else { observer.clock.correct(date)? };
    let signal = Signal { satellite, date, receiver: if let Kind::OneWay(_) = kind { observer.at(earth, date) } else { observer.seen(earth, date)? }.0 };
    let place = |o: &Observer, d: Epoch| Ok(o.seen(earth, d)?.0);
    let after = |d: Epoch| d.since(satellite.date);
    let relay = |emitter: &Observer, received: Epoch| {
        let [up, down] = signal.return_trip(date, None, false, |d| place(emitter, d))?;
        let date = received;
        let transit = date.shifted(-down);
        Ok(Passage::new(after(transit), [transit.shifted(-up), satellite.stamp(transit), date], false))
    };
    match kind {
        Kind::Range { two_way: true } | Kind::RangeRate { two_way: true } => relay(observer, date),
        Kind::BistaticRange { emitter } | Kind::BistaticRangeRate { emitter } => relay(&emitter, super::handed_on(date, measured)),
        Kind::TurnAroundRange { second } => {
            let late = after(measured);
            let times = signal.turn_around(late, |d| place(observer, d), |d| place(&second, d))?;
            Ok(Passage::turn_around(satellite, date, late, times, false))
        }
        Kind::Phase { .. } => {
            let step = after(date) - signal.from(satellite.date, false)?;
            Ok(Passage::new(step, [satellite.date.shifted(step), date], false))
        }
        // Orekit leaves the state where it is
        Kind::OneWay(_) => {
            let arrival = satellite.clock.correct(measured)?;
            let time = super::delay(satellite.straight(after(arrival)).0, arrival, 0.0, false, |d| place(observer, d))?;
            Ok(Passage::new(0.0, [arrival.shifted(-time), arrival], false))
        }
        _ => {
            let sent = date.shifted(-signal.first()?);
            Ok(Passage::new(after(sent), [satellite.stamp(sent), date], false))
        }
    }
}

/// A measurement from a station, and where its signal was.
pub(crate) struct Case<'a> { pub kind: &'a Kind<'a>, pub earth: &'a Earth, pub observer: &'a Observer<'a>, pub satellite: &'a Satellite<'a>, pub date: Epoch, pub passage: &'a Passage,
    /// See [`super::Corrections`].
    pub others: &'a [f64] }

impl Case<'_> {
    /// Position and velocity of a station as Orekit has them where it looks for derivatives.
    pub fn rounded(&self, o: &Observer, date: Epoch) -> End { End::values(date, Place::known(o, self.earth).moving(Moment::still(date))) }

    fn plain(&self, o: &Observer, date: Epoch) -> End { End::new(date, o.at(self.earth, date)) }

    /// The ends of the ways, the first one first, of a measurement whose signal goes there and at most back: how many, and where the satellite was.
    pub fn ends(&self) -> Result<([End; 3], usize), Error> {
        let (observer, satellite, Passage { dates, with_derivatives, .. }) = (self.observer, self.satellite, *self.passage);
        let there = || Ok::<_, Error>(End::of(&self.passage.satellite(satellite)?));
        let two = |a, b| Ok::<_, Error>(([a, b, b], 2));
        let relay = |emitter: &Observer| Ok(([self.plain(emitter, dates[0]), there()?, self.plain(observer, dates[2])], 3));
        match self.kind {
            Kind::Range { two_way: true } => relay(observer),
            Kind::BistaticRange { emitter } => relay(emitter),
            Kind::Phase { .. } if with_derivatives => {
                two(rounded(satellite, dates[0])?, End::values(dates[1], Place::known(observer, self.earth).moving_in_own_frame(Moment::still(dates[1]))))
            }
            Kind::OneWay(_) => {
                let sender = if with_derivatives { self.rounded(observer, dates[0]) } else { self.plain(observer, dates[0]) };
                two(sender, End::new(dates[1], satellite.straight(dates[1].since(satellite.date))))
            }
            _ => two(there()?, self.plain(observer, dates[1])),
        }
    }
}

/// The satellite some time later as [`Orbit::at`] has it.
pub(super) fn rounded(satellite: &Satellite, date: Epoch) -> Result<End, Error> {
    let there = Orbit::of(satellite, 0).at(Moment::still(date))?;
    Ok(End::values(date, (there.p, there.v)))
}
