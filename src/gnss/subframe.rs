//! Subframes of the navigation message that GPS satellites send on L1 C/A (LNAV), 10 words of 30 bits each: IS-GPS-200, figure 40-1.
//!
//! As in Orekit, the numbers have the sign their bits have in 32 bits (NEW-15), and `cuc` and `cus` are too large by pi (NEW-16).
use super::almanac::PI;
use super::rtcm::{Bits, Failure as End};
use crate::math::fast::scalb;

/// Why a subframe cannot be read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Failure {
    /// Less than 300 bits.
    End,
    /// The parity of a word is wrong; its number from 1.
    Parity(i32),
    /// The preamble, the number of the subframe or that of its page is none.
    Invalid(i32),
}

/// Times are in seconds and angles in radians.
#[derive(Clone, Copy, Debug)]
pub struct SubFrame {
    pub message: i32, pub integrity: i32, pub time_of_week: i32, pub alert: i32, pub anti_spoofing: i32, pub number: i32,
    /// Identify the page of subframes 4 and 5, 0 for the others. For an almanac, the second one is the number of the satellite.
    pub data: i32, pub satellite: i32,
    pub content: Content,
}

#[derive(Clone, Copy, Debug)]
pub enum Content {
    /// Subframe 1. The group delay is in units of 2^-31 s, the time of clock in 16 s; the clock is given by its offset and derivatives.
    Clock { week: i32, l2_codes: i32, accuracy_index: i32, health: i32, issue: i32, l2p_flag: i32, reserved: [i32; 4], group_delay: i32, time: i32, clock: [f64; 3] },
    /// Subframe 2.
    Shape { issue: i32, crs: f64, motion: f64, anomaly: f64, cuc: f64, e: f64, cus: f64, root: f64, time: i32, fit_interval: i32, data_offset: i32 },
    /// Subframe 3.
    Plane { cic: f64, node: f64, cis: f64, i: f64, crc: f64, perigee: f64, node_rate: f64, issue: i32, i_rate: f64 },
    /// Pages 1 to 24 of subframe 5, and some of 4. The inclination is relative to 0.3 semicircles.
    Almanac { e: f64, time: i32, i: f64, node_rate: f64, health: i32, root: f64, node: f64, perigee: f64, anomaly: f64, clock: [f64; 2] },
    /// Page 25 of subframe 5: health of satellites 1 to 24.
    Health { time: i32, week: i32, health: [i32; 24], reserved: [i32; 2] },
    /// Reserved words; the seventh one is in two parts for the numbers 57 to 62, and whole, with a last 0, for 53 to 55.
    Reserved([i32; 9]),
    /// Page 13 of subframe 4: corrections of ranges; those from the fourth on are not where the message has them (NEW-17).
    Ranges { availability: i32, corrections: [i32; 30] },
    /// Page 18 of subframe 4: ionosphere and UTC.
    Ionosphere { alpha: [f64; 4], beta: [f64; 4], utc: [f64; 2], time: i32, week: i32, leap: i32, leap_week: i32, leap_day: i32, next_leap: i32, reserved: i32 },
    /// Page 25 of subframe 4: the health of satellites 25 to 32 is in `reserved[0]` and the first seven of `health` (NEW-18).
    Configuration { anti_spoofing: [i32; 32], reserved: [i32; 2], health: [i32; 8] },
    /// Almanac of a satellite that does not exist.
    Dummy,
}

const PREAMBLE: i32 = 0x8b;
/// Which bits of a word and which of the last two of the word before it enter each bit of its parity.
const PARITY: [(i32, i32); 6] = [(2, 0x3B1F3480), (1, 0x1D8F9A40), (2, 0x2EC7CD00), (1, 0x1763E680), (1, 0x2BB1F340), (2, 0x0B7A89C0)];

/// Whether the parity of a word is right, given the one before it.
pub fn parity(previous: i32, word: i32) -> bool {
    let bits = PARITY.iter().fold(0, |bits, (last, mask)| bits << 1 | ((previous & last).count_ones() + (word & mask).count_ones()) as i32 & 1);
    bits == word & 0x3F
}

/// Pieces of a word by its number, how far they are from its end, and how many bits they have.
struct Words([i32; 10]);

impl Words {
    fn int(&self, word: usize, shift: u32, n: u32) -> i32 { self.0[word - 1] >> shift & ((1 << n) - 1) }
    fn scaled(&self, word: usize, shift: u32, n: u32, power: i32) -> f64 { scalb(self.int(word, shift, n) as f64, power) }
    /// 32 bits: the last 8 of the data of a word and all of the next.
    fn long(&self, word: usize, power: i32) -> f64 { scalb((self.int(word, 6, 8) << 24 | self.int(word + 1, 6, 24)) as f64, power) }
}

impl SubFrame {
    pub fn parse(data: &[u8]) -> Result<Self, Failure> {
        let (mut b, mut words) = (Bits { data, at: 0 }, [0; 10]);
        for w in &mut words { *w = b.int(30).map_err(|_: End| Failure::End)?; }
        for i in 0..10 { if !parity(if i == 0 { 0 } else { words[i - 1] }, words[i]) { return Err(Failure::Parity(i as i32 + 1)); } }
        let w = Words(words);
        let (number, page) = (w.int(2, 8, 3), w.int(3, 22, 6));
        let content = match (number, page) {
            (1, _) => Content::Clock {
                week: w.int(3, 20, 10), l2_codes: w.int(3, 18, 2), accuracy_index: w.int(3, 14, 4), health: w.int(3, 8, 6), issue: w.int(3, 6, 2) << 8 | w.int(8, 22, 8),
                l2p_flag: w.int(4, 29, 1), reserved: [w.int(4, 6, 23), w.int(5, 6, 24), w.int(6, 6, 24), w.int(7, 14, 16)], group_delay: w.int(7, 6, 8),
                time: w.int(8, 6, 16), clock: [w.scaled(10, 8, 22, -31), w.scaled(9, 6, 16, -43), w.scaled(9, 22, 8, -55)],
            },
            (2, _) => Content::Shape {
                issue: w.int(3, 22, 8), crs: w.scaled(3, 6, 16, -5), motion: w.scaled(4, 14, 16, -43) * PI, anomaly: w.long(4, -31) * PI, cuc: w.scaled(6, 14, 16, -29) * PI,
                e: w.long(6, -33), cus: w.scaled(8, 14, 16, -29) * PI, root: w.long(8, -19), time: w.int(10, 14, 16) << 4, fit_interval: w.int(10, 13, 1),
                data_offset: w.int(10, 8, 5) * 900,
            },
            (3, _) => Content::Plane {
                cic: w.scaled(3, 14, 16, -29), node: w.long(3, -31) * PI, cis: w.scaled(5, 14, 16, -29), i: w.long(5, -31) * PI, crc: w.scaled(7, 14, 16, -5),
                perigee: w.long(7, -31) * PI, node_rate: w.scaled(9, 6, 24, -43) * PI, issue: w.int(10, 22, 8), i_rate: w.scaled(10, 8, 14, -43) * PI,
            },
            (5, 25) => Content::Health {
                time: w.int(3, 14, 8) << 12, week: w.int(3, 6, 8), health: std::array::from_fn(|i| w.int(4 + i / 4, 24 - 6 * (i as u32 % 4 + 1), 6)),
                reserved: [w.int(10, 24, 6), w.int(10, 8, 16)],
            },
            (4, 25..=32) | (5, _) => Content::Almanac {
                e: w.scaled(3, 6, 16, -21), time: w.int(4, 22, 8) << 12, i: w.scaled(4, 6, 16, -19) * PI, node_rate: w.scaled(5, 14, 16, -38) * PI, health: w.int(5, 6, 8),
                root: w.scaled(6, 6, 24, -11), node: w.scaled(7, 6, 24, -23) * PI, perigee: w.scaled(8, 6, 24, -23) * PI, anomaly: w.scaled(9, 6, 24, -23) * PI,
                clock: [scalb((w.int(10, 22, 8) << 3 | w.int(10, 8, 3)) as f64, -20), w.scaled(10, 11, 11, -38)],
            },
            (4, 0) => Content::Dummy,
            (4, 57..=62) => Content::Reserved([w.int(3, 6, 16), w.int(4, 6, 24), w.int(5, 6, 24), w.int(6, 6, 24), w.int(7, 6, 24), w.int(8, 6, 24), w.int(9, 22, 8), w.int(9, 6, 16), w.int(10, 8, 22)]),
            (4, 53..=55) => Content::Reserved([w.int(3, 6, 16), w.int(4, 6, 24), w.int(5, 6, 24), w.int(6, 6, 24), w.int(7, 6, 24), w.int(8, 6, 24), w.int(9, 6, 24), w.int(10, 8, 22), 0]),
            (4, 52) => {
                let (mut corrections, mut word, mut shift) = ([0; 30], 3, 20);
                for c in &mut corrections {
                    if shift >= 12 { shift -= 6; *c = w.int(word, shift, 6); } else {
                        // the rest is at the start of the next word
                        let (first, rest) = (shift - 6, 12 - shift);
                        *c = w.int(word, 6, first) << rest | w.int(word + 1, 30 - rest, rest);
                        (word, shift) = (word + 1, shift + 24);
                    }
                }
                Content::Ranges { availability: w.int(3, 20, 2), corrections }
            }
            (4, 56) => {
                let per = [1.0, 1.0 / PI, 1.0 / PI / PI, 1.0 / PI / PI / PI];
                let terms = |at: [(usize, u32); 4], powers: [i32; 4]| std::array::from_fn(|k| w.scaled(at[k].0, at[k].1, 8, powers[k]) * per[k]);
                Content::Ionosphere {
                    alpha: terms([(3, 14), (3, 6), (4, 22), (4, 14)], [-30, -27, -24, -24]), beta: terms([(4, 6), (5, 22), (5, 14), (5, 6)], [11, 14, 16, 16]),
                    utc: [scalb((w.int(7, 6, 24) << 8 | w.int(8, 22, 8)) as f64, -30), w.scaled(6, 6, 24, -50)], time: w.int(8, 14, 8) << 12, week: w.int(8, 6, 8),
                    leap: w.int(9, 22, 8), leap_week: w.int(9, 14, 8), leap_day: w.int(9, 6, 8), next_leap: w.int(10, 22, 8), reserved: w.int(10, 8, 14),
                }
            }
            (4, 63) => {
                // after two places in word 3, 6 in each word; then 1 health in word 8, 4 in word 9 and 3 in word 10
                let mode = |i: usize| w.int(3 + (i + 2) / 6, 26 - 4 * ((i + 2) as u32 % 6), 4);
                let health = |i: usize| if i == 0 { w.int(8, 6, 6) } else if i < 8 { w.int(9 + (i - 1) / 4, 24 - 6 * ((i - 1) as u32 % 4), 6) } else { 0 };
                Content::Configuration { anti_spoofing: std::array::from_fn(mode), reserved: [health(0), w.int(10, 8, 4)], health: std::array::from_fn(|i| health(i + 1)) }
            }
            (4, _) => return Err(Failure::Invalid(page)),
            _ => return Err(Failure::Invalid(number)),
        };
        if w.int(1, 22, 8) != PREAMBLE { return Err(Failure::Invalid(w.int(1, 22, 8))); }
        let (data, satellite) = if number > 3 { (w.int(3, 28, 2), page) } else { (0, 0) };
        Ok(Self { message: w.int(1, 8, 14), integrity: w.int(1, 7, 1), time_of_week: w.int(2, 13, 17) * 6, alert: w.int(2, 12, 1), anti_spoofing: w.int(2, 11, 1), number, data, satellite, content })
    }
}
