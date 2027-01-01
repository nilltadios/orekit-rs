//! Binary time codes of CCSDS 301.0-B: unsegmented (CUC) and segmented (CDS and CCS).
use super::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use crate::errors::{Error, Orekit};

type Outcome<T> = Result<T, Error>;

const CCSDS_EPOCH: Date = Date { year: 1958, month: 1, day: 1 };
/// Attoseconds of one unit in each byte after the seconds, as numerators and denominators. Smaller parts are cut off byte by byte.
const FRACTIONS: [(i64, i64); 7] = [(3906250000000000, 1), (15258789062500, 1), (3814697265625, 1 << 6), (3814697265625, 1 << 14), (3814697265625, 1 << 22), (3814697265625, 1 << 30), (3814697265625, 1 << 38)];

/// Java takes bytes for numbers with a sign.
fn preamble_error<T>(field: u8) -> Outcome<T> { Err(Error::new(Orekit::CcsdsDateInvalidPreambleField, [format!("0x{:X}", field as i8 as i32).into()])) }

fn number(bytes: &[u8]) -> i64 { bytes.iter().fold(0, |n, &b| n << 8 | b as i64) }

fn check(time: &[u8], length: usize) -> Outcome<()> { if time.len() == length { Ok(()) } else { Err(Error::new(Orekit::CcsdsDateInvalidLengthTimeField, [time.len().into(), length.into()])) } }

/// The instant of an unsegmented code. `epoch` is the one agreed on, for codes that do not count from 1958 (TAI). The second field of the preamble counts only if
/// the first bit of the first one is set.
pub fn unsegmented(preamble: [u8; 2], time: &[u8], epoch: Option<Epoch>) -> Outcome<Epoch> {
    let epoch = match preamble[0] & 0x70 {
        0x10 => Epoch(TimeOffset { seconds: CCSDS_EPOCH.j2000_day() as i64 * 86400 - 43200, attos: 0 }),
        0x20 => epoch.ok_or(Orekit::CcsdsDateMissingAgencyEpoch)?,
        _ => return preamble_error(preamble[0]),
    };
    let (mut coarse, mut fine) = (1 + (preamble[0] >> 2 & 3) as usize, (preamble[0] & 3) as usize);
    if preamble[0] & 0x80 != 0 { coarse += (preamble[1] >> 5 & 3) as usize; fine += (preamble[1] >> 2 & 7) as usize; }
    check(time, coarse + fine)?;
    if fine > FRACTIONS.len() { return Err(Error::unchecked("more than 7 bytes for the fraction of a second")); }
    let attos = time[coarse..].iter().zip(FRACTIONS).map(|(&b, (n, d))| b as i64 * n / d).sum();
    Ok(epoch.shifted_exact(TimeOffset::new(number(&time[..coarse]), attos)))
}

/// The instant of a code with days. `epoch` is the one agreed on, for codes that do not count from 1958.
pub fn day_segmented(preamble: u8, time: &[u8], epoch: Option<Date>, utc: &Utc) -> Outcome<Epoch> {
    if preamble & 0xF0 != 0x40 { return preamble_error(preamble); }
    let epoch = if preamble & 8 == 0 { CCSDS_EPOCH } else { epoch.ok_or(Orekit::CcsdsDateMissingAgencyEpoch)? };
    if preamble & 3 == 3 { return preamble_error(preamble); }
    let days = 2 + (preamble >> 2 & 1) as usize;
    check(time, days + 4 + 2 * (preamble & 3) as usize)?;
    let (milliseconds, rest) = (number(&time[days..days + 4]), number(&time[days + 4..]));
    let attos = milliseconds % 1000 * 1_000_000_000_000_000 + rest * if preamble & 3 == 1 { 1_000_000_000_000 } else { 1_000_000 };
    let day = epoch.j2000_day().checked_add(number(&time[..days]) as i32).ok_or_else(|| Error::refused("a day beyond the numbers of 32 bits"))?;
    instant(Date::from_j2000_day(day), TimeOffset::new(milliseconds / 1000, attos), utc)
}

/// The instant of a code with a year, and month and day or the day of the year. As in Orekit, all numbers are binary.
pub fn calendar_segmented(preamble: u8, time: &[u8], utc: &Utc) -> Outcome<Epoch> {
    if preamble & 0xF0 != 0x50 || preamble & 7 == 7 { return preamble_error(preamble); }
    check(time, 7 + (preamble & 7) as usize)?;
    let year = number(&time[..2]) as i32;
    let date = if preamble & 8 == 0 { Date::new(year, time[2] as i32, time[3] as i32) } else {
        Date::from_day_of_year(year, number(&time[2..4]) as i32)
    };
    let [hour, minute, second] = [4, 5, 6].map(|i| time[i] as i64);
    let (part, unit) = time[7..].iter().fold((0, 1_000_000_000_000_000_000), |(p, u), &b| (100 * p + b as i64, u / 100));
    instant(date?, TimeOffset::new(3600 * hour + 60 * minute + second, part * unit), utc)
}

/// A time of day in UTC, which may be in a leap second at its end.
fn instant(date: Date, time: TimeOffset, utc: &Utc) -> Outcome<Epoch> {
    if time.seconds > 86400 { return Err(Error::new(Orekit::OutOfRangeSecondsNumberDetail, [time.to_f64().into(), 0.into(), 86401.into()])); }
    let minutes = (time.seconds / 60).min(1439) as i32;
    let time = DateTime { date, hour: minutes / 60, minute: minutes % 60, second: time - TimeOffset::new(60 * minutes as i64, 0) };
    Ok(Scale::Utc(utc).to_epoch(&time))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_of_the_same_instant() {
        let utc = Utc::parse_tai_utc_dat(" 1999 JAN  1 =JD 2451179.5  TAI-UTC=  32.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let noon = Scale::Utc(&utc).to_epoch(&DateTime::new(2000, 1, 1, 12, 0, 0.5).unwrap());
        let half = 500_u32.to_be_bytes();
        assert_eq!(day_segmented(0x40, &[&15340_u16.to_be_bytes()[..], &(43_200_500_u32).to_be_bytes()].concat(), None, &utc), Ok(noon));
        assert_eq!(day_segmented(0x4D, &[&[0, 0, 0][..], &(43_200_000_u32).to_be_bytes(), &[0, 0]].concat(), Some(Date { year: 2000, month: 1, day: 1 }), &utc), Ok(noon.shifted(-0.5)));
        for (preamble, day) in [(0x51, [1, 1]), (0x59, [0, 1])] { assert_eq!(calendar_segmented(preamble, &[7, 208, day[0], day[1], 12, 0, 0, 50], &utc), Ok(noon)); }
        assert_eq!(unsegmented([0x2D, 0], &[0, 0, 0, 32, 128], Some(noon.shifted(-32.5))), Ok(noon));
        assert_eq!(unsegmented([0x1C, 0], &1_325_419_232_u32.to_be_bytes(), None), Ok(noon.shifted(-0.5)));
        for (preamble, bytes) in [(0x43, &half[..]), (0x30, &half), (0x48, &[0; 6]), (0x40, &half), (0x40, &[0, 0, 0xFF, 0, 0, 0])] { assert!(day_segmented(preamble, bytes, None, &utc).is_err()); }
        assert!(unsegmented([0x9F, 0x7C], &[0; 17], None).is_err() && calendar_segmented(0x50, &[7, 208, 2, 30, 0, 0, 0], &utc).is_err());
    }
}
