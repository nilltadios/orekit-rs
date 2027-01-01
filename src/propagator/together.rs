//! Several satellites that are propagated at the same time and seen together, step by step (`PropagatorsParallelizer`, `MultisatStepNormalizer`).
use crate::errors::Error;
use super::{Along, EventHandler, Events, Propagator, State, Step, StepHandler, never_there, no_start, nowhere};
use crate::events::{Detector, Scene};
use crate::time::Epoch;
use std::sync::mpsc::{channel, Receiver, Sender};
use std::thread;

/// Sees the steps of all satellites (`MultiSatStepHandler`). Each time all steps have the same two ends. An error ends all propagations.
pub trait GroupHandler {
    /// With the state of each satellite at the start, and the date where the propagations are to end.
    fn begin(&mut self, _starts: &[State], _target: Epoch) -> Result<(), Error> { Ok(()) }
    fn step(&mut self, steps: &[&dyn Step]) -> Result<(), Error>;
    fn finish(&mut self, _ends: &[State]) -> Result<(), Error> { Ok(()) }
}

/// Sees the states of all satellites at equal distances (`MultiSatFixedStepHandler`).
pub trait FixedGroupHandler {
    fn begin(&mut self, _starts: &[State], _target: Epoch, _seconds: f64) -> Result<(), Error> { Ok(()) }
    fn step(&mut self, states: &[State]) -> Result<(), Error>;
    /// The last states, which need not be at such a distance.
    fn finish(&mut self, _ends: &[State]) -> Result<(), Error> { Ok(()) }
}

/// Turns common steps into states at equal distances from the start.
pub struct EveryTogether<H> { seconds: f64, handler: H, last: Vec<State> }

impl<H: FixedGroupHandler> EveryTogether<H> {
    /// The sign of the distance does not matter.
    pub fn new(seconds: f64, handler: H) -> Self { Self { seconds: seconds.abs(), handler, last: Vec::new() } }
    pub fn into_inner(self) -> H { self.handler }
}

impl<H: FixedGroupHandler> GroupHandler for EveryTogether<H> {
    fn begin(&mut self, starts: &[State], target: Epoch) -> Result<(), Error> {
        self.last = starts.to_vec();
        self.handler.begin(starts, target, self.seconds)
    }
    fn step(&mut self, steps: &[&dyn Step]) -> Result<(), Error> {
        let (Some(first), Some(last)) = (steps.first(), self.last.first()) else { return Ok(()) };
        let (forward, end) = (first.forward(), first.current()?.date);
        let seconds = if forward { self.seconds } else { -self.seconds };
        let mut next = last.date.shifted(seconds);
        while forward != (next > end) {
            self.handler.step(&self.last)?;
            self.last = steps.iter().map(|s| s.at(next)).collect::<Result<_, _>>()?;
            next = next.shifted(seconds);
        }
        Ok(())
    }
    fn finish(&mut self, ends: &[State]) -> Result<(), Error> {
        self.handler.step(&self.last)?;
        self.handler.finish(ends)
    }
}

/// One of the satellites, with what goes along with it alone.
pub struct Member<'m, 'a> {
    pub propagator: &'m mut (dyn Propagator<'a> + 'm),
    /// Its own handler of steps, which sees each of them before the others do.
    pub steps: Option<&'m mut (dyn StepHandler + Send + 'm)>,
    pub events: Option<(&'m Scene<'m>, &'m [Detector], &'m mut (dyn EventHandler + Send + 'm))>,
    /// See [`Along::keep`].
    pub keep: bool,
}

impl<'m, 'a> Member<'m, 'a> {
    /// A satellite alone.
    pub fn of(propagator: &'m mut (dyn Propagator<'a> + 'm)) -> Self { Self { propagator, steps: None, events: None, keep: false } }
    fn run(self, start: Epoch, target: Epoch, steps: &mut dyn StepHandler) -> Result<State, Error> {
        let events = self.events.map(|(scene, detectors, handler)| Events { scene, detectors, handler: handler as &mut dyn EventHandler });
        self.propagator.run(start, target, Along { steps: Some(steps), events, keep: self.keep })
    }
}

/// The numbers that a propagator integrates for a state, and their rates, see [`Propagator::numbering`].
pub type Numbering<'a> = Box<dyn Fn(&State) -> Option<[Vec<f64>; 2]> + Send + 'a>;

/// What the one who sees all steps asks a propagation that waits at the end of one.
enum Ask { Next, Ends([Epoch; 2]), At(Epoch) }
/// What it answers, or tells by itself. The states at an end are the one inside of its step and what becomes of that at the end of a shorter one.
enum Tell { Began(State), Step { end: Epoch, forward: bool }, Ends(Result<[(State, State); 2], Error>), At(Result<State, Error>), Ended, Gone(Error) }

fn stopped<T>(_: T) -> Error { Error::refused("another propagation has ended all") }

/// The handler in the thread of a propagation, which waits in each step until nobody has a question about it any more.
struct Hand<'h, 'a> { own: Option<&'h mut (dyn StepHandler + Send + 'h)>, numbering: Option<Numbering<'a>>, tell: Sender<Tell>, ask: Receiver<Ask> }

impl Hand<'_, '_> {
    /// The state inside of a step, and what Orekit makes of it at the end of a shorter one: numbers and a state of these again.
    fn cut(&self, step: &dyn Step, date: Epoch) -> Result<(State, State), Error> {
        let inside = step.at(date)?;
        let Some(numbering) = &self.numbering else { return Ok((inside.clone(), inside)) };
        let [numbers, rates] = numbering(&inside).ok_or_else(|| nowhere(date))?;
        let end = step.of_numbers(inside.date, &numbers, &rates)?;
        Ok((inside, end))
    }
}

impl StepHandler for Hand<'_, '_> {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> {
        if let Some(own) = &mut self.own { own.begin(start, target)?; }
        self.tell.send(Tell::Began(start.clone())).map_err(stopped)
    }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> {
        if let Some(own) = &mut self.own { own.step(step)?; }
        self.tell.send(Tell::Step { end: step.current()?.date, forward: step.forward() }).map_err(stopped)?;
        loop {
            let answer = match self.ask.recv().map_err(stopped)? {
                Ask::Next => return Ok(()),
                Ask::Ends([from, to]) => Tell::Ends(self.cut(step, from).and_then(|from| Ok([from, self.cut(step, to)?]))),
                Ask::At(date) => Tell::At(step.at(date)),
            };
            self.tell.send(answer).map_err(stopped)?;
        }
    }
    fn finish(&mut self, end: &State) -> Result<(), Error> {
        if let Some(own) = &mut self.own { own.finish(end)?; }
        self.tell.send(Tell::Ended).map_err(stopped)
    }
}

/// A propagation as the one who sees all steps knows it.
struct Track { ask: Sender<Ask>, tell: Receiver<Tell>, start: Option<State>, end: Epoch, forward: bool, integrated: bool, ended: bool,
    /// The state at the end of its step, and at the ends of the common one, each inside of the step and at the end of a shorter one.
    last: Option<(State, State)>, shown: [Option<State>; 2] }

impl Track {
    /// Waits for the next step or the end.
    fn wait(&mut self) -> Result<(), Error> {
        loop {
            match self.tell.recv().map_err(|_| Error::refused("a propagation ended without an answer"))? {
                Tell::Began(state) => self.start = Some(state),
                Tell::Step { end, forward } => { (self.end, self.forward) = (end, forward); return Ok(()); }
                Tell::Ended => { self.ended = true; return Ok(()); }
                Tell::Gone(why) => return Err(why),
                Tell::Ends(_) | Tell::At(_) => {}
            }
        }
    }
    fn next(&mut self) -> Result<(), Error> { self.ask.send(Ask::Next).map_err(stopped)?; self.wait() }
    /// After the end this only knows the last date, and nobody needs more then.
    fn cut(&mut self, ends: [Epoch; 2]) -> Result<(), Error> {
        if !self.ended {
            self.ask.send(Ask::Ends(ends)).map_err(stopped)?;
            let Tell::Ends(states) = self.tell.recv().map_err(stopped)? else { return Err(stopped(())) };
            let [from, to] = states?;
            self.shown = [Some(from.1), Some(to.1.clone())];
            self.last = Some(to);
        } else { self.shown = [0, 1].map(|_| self.last.as_ref().map(|last| last.1.clone())); }
        Ok(())
    }
}

impl Step for Track {
    fn previous(&self) -> Result<&State, Error> { self.shown[0].as_ref().ok_or_else(no_start) }
    fn current(&self) -> Result<&State, Error> { self.shown[1].as_ref().ok_or_else(no_start) }
    fn interpolated(&self) -> [bool; 2] { [self.integrated; 2] }
    fn forward(&self) -> bool { self.forward }
    fn at(&self, date: Epoch) -> Result<State, Error> {
        if self.ended { return self.last.as_ref().filter(|last| last.0.date == date).map(|last| last.0.clone()).ok_or_else(|| never_there(date)); }
        self.ask.send(Ask::At(date)).map_err(stopped)?;
        if let Tell::At(state) = self.tell.recv().map_err(stopped)? { state } else { Err(stopped(())) }
    }
}

/// A single satellite needs no thread, and its steps stay as they are.
struct Alone<'h>(&'h mut dyn GroupHandler);

impl StepHandler for Alone<'_> {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> { self.0.begin(std::slice::from_ref(start), target) }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> { self.0.step(&[step]) }
    fn finish(&mut self, end: &State) -> Result<(), Error> { self.0.finish(std::slice::from_ref(end)) }
}

/// The same after the own handler of the satellite.
struct Two<'h> { own: &'h mut dyn StepHandler, others: Alone<'h> }

impl StepHandler for Two<'_> {
    fn begin(&mut self, start: &State, target: Epoch) -> Result<(), Error> { self.own.begin(start, target)?; self.others.begin(start, target) }
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> { self.own.step(step)?; self.others.step(step) }
    fn finish(&mut self, end: &State) -> Result<(), Error> { self.own.finish(end)?; self.others.finish(end) }
}

/// Propagates all satellites from one date to another, each in a thread of its own, and shows their steps together; gives the last states. When an event stops one of them, all end there.
///
/// As in Orekit the states at the ends of common steps of integrated satellites are made again from the numbers that are integrated, and so can have other last digits than those between them. For
/// satellites with mean elements whose states are osculating Orekit adds the short-period terms once more there (F486), and it never returns if a propagation has no step (F487), which is an error here.
pub fn propagate_together(mut members: Vec<Member>, start: Epoch, target: Epoch, handler: &mut dyn GroupHandler) -> Result<Vec<State>, Error> {
    if members.len() < 2 {
        let Some(mut one) = members.pop() else { return Ok(Vec::new()) };
        let (own, mut others) = (one.steps.take(), Alone(handler));
        let end = match own { Some(own) => one.run(start, target, &mut Two { own, others }), None => one.run(start, target, &mut others) };
        return end.map(|end| vec![end]);
    }
    let sign = 1.0f64.copysign(target.since(start));
    thread::scope(|scope| {
        let (mut tracks, mut threads) = (Vec::with_capacity(members.len()), Vec::with_capacity(members.len()));
        for mut member in members {
            let ((ask, asked), (tell, told)) = (channel(), channel());
            let numbering = member.propagator.numbering();
            let mut track = Track { ask, tell: told, start: None, end: start, forward: true, integrated: numbering.is_some(), ended: false, last: None, shown: [None, None] };
            threads.push(scope.spawn(move || {
                let mut hand = Hand { own: member.steps.take(), numbering, tell: tell.clone(), ask: asked };
                let end = member.run(start, target, &mut hand);
                if let Err(why) = &end { let _ = tell.send(Tell::Gone(why.clone())); }
                end
            }));
            track.wait()?;
            tracks.push(track);
        }
        let starts: Vec<State> = tracks.iter().filter_map(|t| t.start.clone()).collect();
        handler.begin(&starts, target)?;
        let mut from = start;
        loop {
            let first = (1..tracks.len()).fold(0, |first, i| if sign * tracks[first].end.since(tracks[i].end) > 0.0 { i } else { first });
            let to = tracks[first].end;
            for track in &mut tracks { track.cut([from, to])?; }
            handler.step(&tracks.iter().map(|t| t as &dyn Step).collect::<Vec<_>>())?;
            from = to;
            if tracks[first].ended {
                for (i, track) in tracks.iter_mut().enumerate() { if i != first && !track.ended { track.next()?; } }
                break;
            }
            tracks[first].next()?;
        }
        let ends = tracks.into_iter().zip(threads).map(|(track, thread)| {
            // one that has not come to its end yet is stopped
            let here = if track.ended { None } else { Some(track.at(from)?) };
            drop(track);
            let end = thread.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            here.map_or(end, Ok)
        }).collect::<Result<Vec<_>, _>>()?;
        handler.finish(&ends)?;
        Ok(ends)
    })
}
