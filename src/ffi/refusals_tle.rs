//! What Orekit refuses of two-line elements, for [`super::refusals`].
use super::refusals::Words;
use super::Context;
use crate::errors::Error;
use crate::math::Vector3;
use crate::time::{Scale, Utc};
use crate::tle::{ResonanceCursor, Sgp4, Tle};

/// Any first line: the designations in it are written again.
const FIRST: &str = "1 25544U 98067A   20001.00000000  .00000000  00000-0  00000-0 0  9990";

pub(super) fn answer(ctx: &Context, name: &str, mut q: Words) -> Result<(), Error> {
    let utc = &ctx.earth.utc;
    match name {
        "form of two lines" => { let one = q.text().to_string(); Tle::is_format_ok(&one, q.text()).map(|_| ()) }
        "two lines" => { let one = q.text().to_string(); Tle::parse(&one, q.text(), utc).map(|_| ()) }
        "elements in lines" => lines(utc, q),
        _ => {
            let one = q.text().to_string();
            let model = Sgp4::new(Tle::parse(&one, q.text(), utc)?);
            // Orekit looks at the elements at once
            for minutes in [0.0, q.number()] { model.at_minutes(minutes, &mut ResonanceCursor::default())?; }
            Ok(())
        }
    }
}

/// Elements as numbers, as two lines; or the elements for a state.
fn lines(utc: &Utc, mut q: Words) -> Result<(), Error> {
    let (satellite, element_number, revolution, epoch) = (q.whole() as u32, q.whole() as u32, q.whole(), q.date());
    let [mean_motion, mean_motion_dot, mean_motion_ddot, e, i, pa, raan, mean_anomaly, bstar] = q.numbers();
    let tle = Tle { satellite, epoch, epoch_utc: Scale::Utc(utc).to_date_time(epoch), mean_motion, mean_motion_dot, mean_motion_ddot, e, i, pa, raan, mean_anomaly, bstar, element_number, revolution };
    if q.whole() == 0 { return tle.lines(FIRST).map(|_| ()); }
    let [x, y, z, vx, vy, vz] = q.numbers();
    Tle::from_state(&tle, epoch, Vector3::new(x, y, z), Vector3::new(vx, vy, vz), utc, Tle::SEARCH).map(|_| ())
}
