//! Units written in CCSDS messages: products and quotients of powers of lengths and times.

/// A scale to SI units, and the powers of length and time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Unit { pub scale: f64, pub length: i32, pub time: i32 }

pub const KM: Unit = Unit { scale: 1.0e3, length: 1, time: 0 };
pub const KM2: Unit = Unit { scale: 1.0e6, length: 2, time: 0 };

impl Unit {
    pub const fn per_second(self, power: i32) -> Self { Self { time: -power, ..self } }

    /// Reads units such as `km/s**2`. Those that Orekit knows beyond metres, kilometres and seconds are refused.
    pub fn parse(text: &str) -> Option<Self> {
        let text = text.replace("**", "^").replace('²', "^2").replace('³', "^3");
        let mut unit = Self { scale: 1.0, length: 0, time: 0 };
        let (mut rest, mut sign) = (text.as_str(), 1);
        loop {
            let end = rest.find(['*', '.', '/']).unwrap_or(rest.len());
            let (name, power) = rest[..end].split_once('^').unwrap_or((&rest[..end], "1"));
            let power = sign * power.parse::<i32>().ok().filter(|p| (1..=9).contains(p))?;
            match (name, power) {
                ("km", 1..) => { unit.scale *= 1.0e3f64.powi(power); unit.length += power; }
                ("m", _) => unit.length += power,
                ("s", _) => unit.time += power,
                _ => return None,
            }
            if end == rest.len() { return Some(unit); }
            sign = if rest.as_bytes()[end] == b'/' { -1 } else { 1 };
            rest = &rest[end + 1..];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn units_of_a_message() {
        for (text, want) in [("km", KM), ("km**2/s", KM2.per_second(1)), ("km²/s^2", KM2.per_second(2)), ("m", Unit { scale: 1.0, ..KM })] {
            assert_eq!(Unit::parse(text), Some(want), "{text}");
        }
        for text in ["", "kg", "km/", "/s", "km**", "km^-1", "km^99999999999", "é"] { assert_eq!(Unit::parse(text), None, "{text}"); }
    }
}
