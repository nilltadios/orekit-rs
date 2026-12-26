//! Models that follow each other in time, each with its own parameters.
use super::Driver;
use crate::time::{Epoch, Scale, Timeline};

/// Models with their parameters, as in Orekit's `TimeSpanDragForce`, `TimeSpanParametricAcceleration` and `TimeSpanEstimatedModel`.
#[derive(Clone, Debug)]
pub struct Models<M> { spans: Timeline<(M, Vec<Driver>)>, usual: &'static [&'static str] }

/// The parameters of all models together, and each model with the date from which on it holds and which of the parameters it takes.
pub struct Shared<M> { pub drivers: Vec<Driver>, pub models: Vec<(Epoch, M, Vec<usize>)> }

impl<M: Clone> Models<M> {
    /// A model for all dates. Later ones whose parameters have one of the `usual` names get longer names.
    pub fn always(model: (M, Vec<Driver>), usual: &'static [&'static str]) -> Self { Self { spans: Timeline::always(model), usual } }

    /// Another model before a date, back to the change before it.
    pub fn before(&mut self, model: (M, Vec<Driver>), date: Epoch, scale: Scale) { let new = self.named(model, " - Before ", date, scale); self.spans.before(date, new, false); }
    /// Another model from a date on, up to the change after it.
    pub fn after(&mut self, model: (M, Vec<Driver>), date: Epoch, scale: Scale) { let new = self.named(model, " - After ", date, scale); self.spans.after(date, new, false); }

    fn named(&self, (model, mut drivers): (M, Vec<Driver>), side: &str, date: Epoch, scale: Scale) -> (M, Vec<Driver>) {
        for d in &mut drivers { if self.usual.contains(&d.name.as_str()) { d.name += &format!("{side}{}", scale.to_date_time(date).text()); } }
        (model, drivers)
    }

    /// Each parameter once by its name: the first one counts, also for the later models with one of this name. As in Orekit, each model takes its parameters in the order of the whole list, not in its own (NEW-4 in
    /// `docs/UPSTREAM-FINDINGS.md`).
    pub fn share(self) -> Shared<M> {
        let spans = self.spans.into_spans();
        let mut drivers: Vec<Driver> = Vec::new();
        for d in spans.iter().flat_map(|(_, (_, own))| own) { if drivers.iter().all(|o| o.name != d.name) { drivers.push(d.clone()); } }
        let models = spans.into_iter().map(|(from, (model, own))| {
            let takes = drivers.iter().enumerate().flat_map(|(k, d)| own.iter().filter(|o| o.name == d.name).map(move |_| k)).collect();
            (from, model, takes)
        }).collect();
        Shared { drivers, models }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn share() {
        let of = |names: &[&str], x: f64| names.iter().map(|n| Driver::new(n, x, 1.0, Driver::FREE).unwrap()).collect::<Vec<_>>();
        let mut models = Models::always(("a", of(&["b", "usual"], 1.0)), &["usual"]);
        models.after(("b", of(&["usual", "c", "b"], 2.0)), Epoch::J2000, Scale::Tt);
        let shared = models.share();
        let all: Vec<_> = shared.drivers.iter().map(|d| (d.name.as_str(), d.value())).collect();
        assert_eq!(all, [("b", 1.0), ("usual", 1.0), ("usual - After 2000-01-01T12:00:00.000", 2.0), ("c", 2.0)]);
        // in the order of the list above, although the second model has "b" last
        assert_eq!(shared.models, [(Epoch::PAST_INFINITY, "a", vec![0, 1]), (Epoch::J2000, "b", vec![0, 2, 3])]);
    }
}
