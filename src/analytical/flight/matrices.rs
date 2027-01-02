//! Derivatives of the states of satellites whose state has changed, as Orekit's harvesters give them.
use crate::errors::Error;
use super::{Flight, Theory};
use crate::analytical::partials::{brouwer_lyddane, eckstein_hechler, kepler, Rows};
use crate::frames::Earth;
use crate::gnss;
use crate::time::{Epoch, Scale};
use crate::tle::partials as tle;

/// Orekit throws an `UnsupportedOperationException`.
pub(crate) fn no_matrices() -> Error { Error::unchecked("this propagator has no state transition matrices") }

impl Flight {
    /// The derivatives of position and velocity at every date by those of the initial state; see [`kepler`] for the order of the dates.
    ///
    /// As in Orekit, they belong to the motion from the last initial state: changes from a date on, such as by impulses, do not count (finding
    /// F267). Only for navigation satellites these are new initial states too, whose place is the one at the reference date. Those of
    /// two-line elements belong to elements for the new initial state, though the satellite goes on with the old ones. Orekit has none for joined flights and
    /// flights with small effects.
    pub fn matrices(&self, earth: &Earth, dates: &[Epoch], out: &mut [Rows<6>]) -> Result<(), Error> {
        if self.has_effects() { return Err(no_matrices()); }
        match (&self.theory, &self.given) {
            // the elements do not give a position
            (Theory::Kepler(_), Some(start)) if start.position.x.is_nan() => return Err(self.unplaced.clone().unwrap_or_else(|| Error::refused("the elements give no position"))),
            (Theory::Kepler(_), Some(start)) => kepler(start, dates, out),
            (Theory::EcksteinHechler(field), Some(start)) => eckstein_hechler(field, start, dates, out)?,
            (Theory::Navigation(satellite, frame), _) => gnss::partials::matrices_of(satellite, *frame, earth, dates, out)?,
            _ => return self.with_drag(earth, dates, out),
        }
        Ok(())
    }

    /// The same with a last column for the drag coefficient M2 of Brouwer-Lyddane or the drag term of two-line elements; other models have none.
    pub fn matrices_with_drag(&self, earth: &Earth, dates: &[Epoch], out: &mut [Rows<7>]) -> Option<Result<(), Error>> {
        (!self.has_effects() && matches!(self.theory, Theory::BrouwerLyddane(..) | Theory::Tle(_))).then(|| self.with_drag(earth, dates, out))
    }

    fn with_drag<const N: usize>(&self, earth: &Earth, dates: &[Epoch], out: &mut [Rows<N>]) -> Result<(), Error> {
        match (&self.theory, &self.given) {
            (Theory::BrouwerLyddane(field, m2), Some(start)) => brouwer_lyddane(field, *m2, start, dates, out),
            (Theory::Tle(model), None) => tle::matrices(model, dates, out),
            (Theory::Tle(model), Some(start)) => tle::matrices_from(start, model.tle().bstar, &Scale::Utc(&earth.utc).to_date_time(start.date), dates, out),
            _ => Err(no_matrices()),
        }
    }
}
