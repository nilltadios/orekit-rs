//! Observation types, satellite systems and time systems that a program defines itself, for files that use letters and names of their own.
//!
//! Orekit's readers of RINEX observation and clock files, and its writer of observation files, take functions for this. As there, the functions
//! replace what is known otherwise: one that should also know the types and systems of the format has to ask [`TypeOf::known`] and
//! [`ScaleOf::known`].
use super::header::FileScale;
use super::observation::Observations;
use super::ObsType;
use crate::time::{TimeOffset, Utc};

/// What a type of observation measures, in the order of the numbers used by the bridge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(i32)]
pub enum Measured { Range, Phase, Doppler, Strength, RangeAndPhase, TimeTransfer }

impl Measured {
    pub fn from_id(id: i32) -> Option<Self> { [Self::Range, Self::Phase, Self::Doppler, Self::Strength, Self::RangeAndPhase, Self::TimeTransfer].get(usize::try_from(id).ok()?).copied() }
}

/// A signal of a satellite system. Two with the same name are the same.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Signal { pub system: u8, pub name: [u8; 3], /** Frequency as a multiple of 10.23 MHz. */ pub ratio: f64 }

/// A type of observation.
#[derive(Clone, Debug, PartialEq)]
pub struct TypeOf {
    /// Not necessarily the name in the file.
    pub name: ObsType,
    pub measured: Measured,
    /// Letter of the tracking code, 0 if there is none. Only types with the same one are combined.
    pub code: u8,
    /// At most one for each system.
    pub signals: Vec<Signal>,
}

impl TypeOf {
    /// A type of the format itself.
    pub fn known(name: &str) -> Option<Self> {
        let name = ObsType::parse(name).filter(ObsType::exists)?;
        let signals = (b'A'..=b'Z').filter_map(|system| { let (name, ratio) = name.carrier(system)?; Some(Signal { system, name, ratio }) }).collect();
        Some(Self { name, measured: name.measured()?, code: name.code(), signals })
    }
}

/// A time scale of a program.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ScaleOf {
    /// This much ahead of TAI.
    Offset(TimeOffset),
    Utc,
    /// Three hours ahead of UTC.
    Glonass,
}

impl ScaleOf {
    /// The scale that observations of a system have in the format itself.
    pub fn known(system: u8) -> Option<Self> {
        Some(match system {
            b'G' | b'E' | b'J' | b'I' => Self::Offset(TimeOffset { seconds: -19, attos: 0 }),
            b'C' => Self::Offset(TimeOffset { seconds: -33, attos: 0 }),
            b'R' => Self::Glonass,
            _ => return None,
        })
    }

    pub(super) fn file(self, utc: &Utc) -> FileScale<'_> { match self { Self::Offset(offset) => FileScale::Offset(offset), Self::Utc => FileScale::Utc(utc), Self::Glonass => FileScale::Glonass(utc) } }
}

/// What a program says about names in a file. `None` from a function means that there is no such thing; the file cannot be read then.
#[derive(Clone, Copy)]
pub struct Definitions<'a> {
    /// The type of a name in the file.
    pub types: &'a dyn Fn(&str) -> Option<TypeOf>,
    /// Name and scale of the dates in observation files of a system. When reading it is asked for only if the first date does not name a scale of the
    /// format and the file is for one system.
    pub scales: &'a dyn Fn(u8) -> Option<(String, ScaleOf)>,
    /// Time system of a clock file: the name with which it is written, and its scale. It is asked for `GPS` in files older than version 3.
    pub systems: &'a dyn Fn(&str) -> Option<(String, ScaleOf)>,
}

/// The types of a file as the program that read it defines them; empty if they are those of the format.
#[derive(Clone, Debug, Default)]
pub(super) struct OwnTypes {
    /// For each list of types in the header, their names.
    pub names: Vec<(u8, Vec<ObsType>)>,
    types: Vec<TypeOf>,
}

impl OwnTypes {
    /// False if there is another type with that name.
    pub fn add(&mut self, t: TypeOf) -> bool {
        match self.types.iter().find(|o| o.name == t.name) { Some(other) => *other == t, None => { self.types.push(t); true } }
    }
}

impl Observations {
    /// What a type of this file measures.
    #[inline]
    pub(super) fn measured(&self, kind: ObsType) -> Option<Measured> {
        if self.own.types.is_empty() { kind.measured() } else { self.own_type(kind).map(|t| t.measured) }
    }

    /// The letter of its tracking code, 0 if there is none.
    pub(super) fn code(&self, kind: ObsType) -> u8 { if self.own.types.is_empty() { kind.code() } else { self.own_type(kind).map_or(0, |t| t.code) } }

    /// Name and frequency, as a multiple of 10.23 MHz, of the signal it is measured on.
    pub(super) fn carrier(&self, kind: ObsType, system: u8) -> Option<([u8; 3], f64)> {
        if self.own.types.is_empty() { return kind.carrier(system); }
        self.own_type(kind)?.signals.iter().find(|s| s.system == system).map(|s| (s.name, s.ratio))
    }

    fn own_type(&self, kind: ObsType) -> Option<&TypeOf> { self.own.types.iter().find(|t| t.name == kind) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_program_adds_to_the_format() {
        let utc = Utc::parse_tai_utc_dat(" 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let types = |name: &str| match name {
            "Q9Z" => Some(TypeOf { name: ObsType::parse("Q9Z")?, measured: Measured::Range, code: b'C', signals: vec![Signal { system: b'K', name: *b"K01", ratio: 100.0 }] }),
            _ => TypeOf::known(name),
        };
        let scales = |system| if system == b'K' { Some(("OWN".into(), ScaleOf::Offset(TimeOffset { seconds: -7, attos: 0 }))) } else { Some((String::new(), ScaleOf::known(system)?)) };
        let line = |text: &str, label: &str| format!("{text:<60}{label}\n");
        let text = |name: &str| [line(&format!("{:<40}K", "     3.04           OBSERVATION DATA"), "RINEX VERSION / TYPE"), line("", "PGM / RUN BY / DATE"), line("x", "MARKER NAME"), line("", "OBSERVER / AGENCY"),
            line("", "REC # / TYPE / VERS"), line("", "ANT # / TYPE"), line("  4000000.0000  1000000.0000  4000000.0000", "APPROX POSITION XYZ"), line("        0.0000        0.0000        0.0000", "ANTENNA: DELTA H/E/N"),
            line(&format!("K    2 {name} L1C"), "SYS / # / OBS TYPES"), line("  2019     1     1     0     0    0.0000000", "TIME OF FIRST OBS"), line("", "END OF HEADER"),
            "> 2019 01 01 00 00  0.0000000  0  1\nK02  20000000.000   100000000.000\n".into()].concat();
        let own = Definitions { types: &types, scales: &scales, systems: &|_| None };
        let file = Observations::parse_with(&text("Q9Z"), &utc, Some(&own)).unwrap();
        assert_eq!(file.epochs[0].date, crate::time::Scale::Tai.to_epoch(&crate::time::DateTime::new(2019, 1, 1, 0, 0, 7.0).unwrap()));
        let [range, phase] = file.types(b'K') else { panic!() };
        assert_eq!((file.measured(*range), file.carrier(*range, b'K')), (Some(Measured::Range), Some((*b"K01", 100.0))));
        // the type of the format has no signal in that system
        assert_eq!((file.measured(*phase), file.carrier(*phase, b'K'), file.carrier(*phase, b'G')), (Some(Measured::Phase), None, Some((*b"G01", 154.0))));
        assert_eq!(phase.name(), "L1C");
        // unknown to the program, or to the format
        assert!(Observations::parse_with(&text("Q8Z"), &utc, Some(&own)).is_err());
        assert!(Observations::parse(&text("Q9Z"), &utc).is_err());
    }
}
