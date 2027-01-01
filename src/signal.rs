//! How long signals travel between things that move, when only one end of their way is known (`org.orekit.signal`).
//!
//! A thing that moves is a function that gives its position at a date, in the frame of the point where the signal is known to be; it may fail, and its error is then the result.
//! Between frames of a [`Tree`](crate::frames::Tree) ask that for the position. With derivatives use the functions that begin with `field_`.
//!
//! ```
//! use orekit_rs::math::Vector3;
//! use orekit_rs::signal::{Travel, Point};
//! use orekit_rs::time::Epoch;
//!
//! let satellite = |date: Epoch| Ok(Vector3::new(2.0e7, 4000.0 * date.since(Epoch::J2000), 0.0));
//! let seconds = Travel::default().from_emitter(satellite, &Point { date: Epoch::J2000, position: Vector3::new(6.4e6, 0.0, 0.0) }, None).unwrap();
//! assert!((seconds - 13.6e6 / 299_792_458.0).abs() < 1.0e-9);
//! ```
use crate::coordinates::Triple;
use crate::errors::Error;
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::measurements::C;
use crate::time::{Epoch, FieldEpoch};

/// Seconds per metre.
const PER_METRE: f64 = 1.0 / C;

/// Where a signal is at a date: where it was sent (`SignalEmissionCondition`) or received (`SignalReceptionCondition`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point { pub date: Epoch, pub position: Vector3 }

/// The same with derivatives.
#[derive(Clone, Copy, Debug)]
pub struct FieldPoint<T> { pub date: FieldEpoch<T>, pub position: Triple<T> }

impl<T: Scalar> From<Point> for FieldPoint<T> { fn from(p: Point) -> Self { Self { date: p.date.into(), position: Triple::fixed(p.position) } } }

/// Decides when the search for a delay has come close enough, from the number of positions that were looked at and the last two delays.
pub trait Close {
    fn close<T: Scalar>(&self, rounds: u32, previous: T, delay: T) -> bool;
}

/// At the first two delays that differ by less than two of the last digits, also of their derivatives, or after 11 positions.
#[derive(Clone, Copy, Debug, Default)]
pub struct Digits;

impl Close for Digits {
    fn close<T: Scalar>(&self, rounds: u32, previous: T, delay: T) -> bool { rounds != 0 && (rounds > 10 || (previous - delay).size() <= 2.0 * delay.ulp().value()) }
}

/// What another one says of the round that comes next, for which a first delay is as good as one that was found (`getWarmedUpModel`).
#[derive(Clone, Copy, Debug, Default)]
pub struct Warm<S>(pub S);

impl<S: Close> Close for Warm<S> {
    fn close<T: Scalar>(&self, rounds: u32, previous: T, delay: T) -> bool { self.0.close(rounds + 1, previous, delay) }
}

/// Finds delays in seconds (`SignalTravelTimeModel` with its timers).
#[derive(Clone, Copy, Debug)]
pub struct Travel<S = Digits>(pub S);

/// Until so many digits agree, as usual in Orekit.
impl Default for Travel { fn default() -> Self { Self(Digits::default()) } }

impl<S: Close> Travel<S> {
    /// `shift` gives the time since the guess from the delay.
    fn search(&self, mover: impl Fn(Epoch) -> Result<Vector3, Error>, first: f64, there: Vector3, guess: Epoch, shift: impl Fn(f64) -> f64) -> Result<f64, Error> {
        let (mut delay, mut previous, mut rounds) = (first, 0.0, 0);
        while !self.0.close(rounds, previous, delay) {
            previous = delay;
            delay = there.distance(mover(guess.shifted(shift(delay)))?) * PER_METRE;
            rounds += 1;
        }
        Ok(delay)
    }

    /// For how long a signal was under way that was received here (`AdjustableEmitterSignalTimer`). Without a guess for the date when it was sent, that comes from the place of the emitter at the reception.
    pub fn from_emitter(&self, emitter: impl Fn(Epoch) -> Result<Vector3, Error>, received: &Point, guess: Option<Epoch>) -> Result<f64, Error> {
        let guess = match guess { Some(date) => date, None => received.date.shifted(-(received.position - emitter(received.date)?).norm() * PER_METRE) };
        let offset = received.date.since(guess);
        self.search(emitter, offset, received.position, guess, |delay| offset - delay)
    }

    /// Where it was sent, by which its delay is given again.
    pub fn emission(&self, emitter: impl Fn(Epoch) -> Result<Vector3, Error>, received: &Point, guess: Option<Epoch>) -> Result<Point, Error> {
        let date = received.date.shifted(-self.from_emitter(&emitter, received, guess)?);
        Ok(Point { date, position: emitter(date)? })
    }

    /// How long a signal that is sent here will be under way (`AdjustableReceiverSignalTimer`).
    pub fn to_receiver(&self, receiver: impl Fn(Epoch) -> Result<Vector3, Error>, sent: &Point, guess: Option<Epoch>) -> Result<f64, Error> {
        let guess = match guess { Some(date) => date, None => sent.date.shifted((receiver(sent.date)? - sent.position).norm() * PER_METRE) };
        let offset = guess.since(sent.date);
        self.search(receiver, offset, sent.position, guess, |delay| delay - offset)
    }

    /// Where it will be received if the guess is the date when it was sent. Orekit adds the delay to the guess, so that any other one gives a later date (F484).
    pub fn reception(&self, receiver: impl Fn(Epoch) -> Result<Vector3, Error>, sent: &Point, guess: Epoch) -> Result<Point, Error> {
        let date = guess.shifted(self.to_receiver(&receiver, sent, Some(guess))?);
        Ok(Point { date, position: receiver(date)? })
    }

    /// The times from the emitter to a relay and from there to the point where a signal was received (`TwoLeggedSignalTimer`). The guesses are those of the dates at the relay and at the emitter; without
    /// them the date of the reception is the first and the date found for the relay the second.
    pub fn by_relay(&self, relay: impl Fn(Epoch) -> Result<Vector3, Error>, emitter: impl Fn(Epoch) -> Result<Vector3, Error>, received: &Point, guesses: Option<[Epoch; 2]>) -> Result<[f64; 2], Error> {
        let second = self.from_emitter(&relay, received, Some(guesses.map_or(received.date, |g| g[0])))?;
        let date = received.date.shifted(-second);
        let first = self.from_emitter(emitter, &Point { date, position: relay(date)? }, Some(guesses.map_or(date, |g| g[1])))?;
        Ok([first, second])
    }

    /// The times from an emitter to the point where a signal was received and to another receiver (`DifferencesOfSignalArrival`). The guesses are those of the dates at the other receiver and at the emitter.
    pub fn to_two(&self, other: impl Fn(Epoch) -> Result<Vector3, Error>, emitter: impl Fn(Epoch) -> Result<Vector3, Error>, received: &Point, guesses: Option<[Epoch; 2]>) -> Result<[f64; 2], Error> {
        let first = self.from_emitter(&emitter, received, guesses.map(|g| g[1]))?;
        let date = received.date.shifted(-first);
        Ok([first, self.to_receiver(other, &Point { date, position: emitter(date)? }, guesses.map(|g| g[0]))?])
    }
}

impl<S: Close> Travel<S> {
    fn field_search<T: Scalar>(&self, mover: impl Fn(&FieldEpoch<T>) -> Result<Triple<T>, Error>, first: T, there: Triple<T>, guess: &FieldEpoch<T>, shift: impl Fn(T) -> T) -> Result<T, Error> {
        let (mut delay, mut previous, mut rounds) = (first, T::ZERO, 0);
        while !self.0.close(rounds, previous, delay) {
            previous = delay + 0.0;
            delay = mover(&guess.shifted_by(shift(delay)))?.distance(there) * PER_METRE;
            rounds += 1;
        }
        Ok(delay)
    }

    /// As [`Self::from_emitter`].
    pub fn field_from_emitter<T: Scalar>(&self, emitter: impl Fn(&FieldEpoch<T>) -> Result<Triple<T>, Error>, received: &FieldPoint<T>, guess: Option<&FieldEpoch<T>>) -> Result<T, Error> {
        let guess = match guess { Some(date) => *date, None => received.date.shifted_by((received.position - emitter(&received.date)?).norm() * -PER_METRE) };
        let offset = received.date.since(&guess);
        self.field_search(emitter, offset, received.position, &guess, |delay| offset - delay)
    }

    /// As [`Self::emission`].
    pub fn field_emission<T: Scalar>(&self, emitter: impl Fn(&FieldEpoch<T>) -> Result<Triple<T>, Error>, received: &FieldPoint<T>, guess: Option<&FieldEpoch<T>>) -> Result<FieldPoint<T>, Error> {
        let date = received.date.shifted_by(-self.field_from_emitter(&emitter, received, guess)?);
        Ok(FieldPoint { date, position: emitter(&date)? })
    }

    /// As [`Self::to_receiver`].
    pub fn field_to_receiver<T: Scalar>(&self, receiver: impl Fn(&FieldEpoch<T>) -> Result<Triple<T>, Error>, sent: &FieldPoint<T>, guess: Option<&FieldEpoch<T>>) -> Result<T, Error> {
        let guess = match guess { Some(date) => *date, None => sent.date.shifted_by((receiver(&sent.date)? - sent.position).norm() * PER_METRE) };
        let offset = guess.since(&sent.date);
        self.field_search(receiver, offset, sent.position, &guess, |delay| delay - offset)
    }

    /// As [`Self::reception`].
    pub fn field_reception<T: Scalar>(&self, receiver: impl Fn(&FieldEpoch<T>) -> Result<Triple<T>, Error>, sent: &FieldPoint<T>, guess: &FieldEpoch<T>) -> Result<FieldPoint<T>, Error> {
        let date = guess.shifted_by(self.field_to_receiver(&receiver, sent, Some(guess))?);
        Ok(FieldPoint { date, position: receiver(&date)? })
    }

    /// As [`Self::by_relay`].
    pub fn field_by_relay<T: Scalar>(&self, relay: impl Fn(&FieldEpoch<T>) -> Result<Triple<T>, Error>, emitter: impl Fn(&FieldEpoch<T>) -> Result<Triple<T>, Error>, received: &FieldPoint<T>, guesses: Option<[FieldEpoch<T>; 2]>)
        -> Result<[T; 2], Error> {
        let second = self.field_from_emitter(&relay, received, Some(guesses.as_ref().map_or(&received.date, |g| &g[0])))?;
        let date = received.date.shifted_by(-second);
        let first = self.field_from_emitter(emitter, &FieldPoint { date, position: relay(&date)? }, Some(guesses.as_ref().map_or(&date, |g| &g[1])))?;
        Ok([first, second])
    }

    /// As [`Self::to_two`].
    pub fn field_to_two<T: Scalar>(&self, other: impl Fn(&FieldEpoch<T>) -> Result<Triple<T>, Error>, emitter: impl Fn(&FieldEpoch<T>) -> Result<Triple<T>, Error>, received: &FieldPoint<T>, guesses: Option<[FieldEpoch<T>; 2]>)
        -> Result<[T; 2], Error> {
        let first = self.field_from_emitter(&emitter, received, guesses.as_ref().map(|g| &g[1]))?;
        let date = received.date.shifted_by(-first);
        Ok([first, self.field_to_receiver(other, &FieldPoint { date, position: emitter(&date)? }, guesses.as_ref().map(|g| &g[0]))?])
    }
}
