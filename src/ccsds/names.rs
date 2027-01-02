//! Names of frames and of centres, with Orekit's spelling where it knows them.

/// What a frame is tied to.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FrameKind { Celestial, Orbit, Spacecraft, Unknown }

#[derive(Clone, Debug, PartialEq)]
pub struct FrameName { pub name: String, pub kind: FrameKind }

/// `known` tells whether it is a body of the solar system or a barycentre.
#[derive(Clone, Debug, PartialEq)]
pub struct Center { pub name: String, pub known: bool }

const ORBIT: [&str; 22] = ["EQW_INERTIAL", "LVLH_ROTATING", "LVLH_INERTIAL", "LVLH", "NSW_ROTATING", "NSW_INERTIAL", "NTW_ROTATING", "NTW_INERTIAL", "PQW_INERTIAL",
    "RSW_ROTATING", "RSW_INERTIAL", "RSW", "RIC", "RTN", "QSW", "TNW_ROTATING", "TNW_INERTIAL", "TNW", "SEZ_ROTATING", "SEZ_INERTIAL", "VNC_ROTATING", "VNC_INERTIAL"];
const EQUIPMENT: [&str; 17] = ["ACC", "ACTUATOR", "AST", "CSS", "DSS", "ESA", "GYRO_FRAME", "GYRO", "IMU_FRAME", "INSTRUMENT", "MTA", "RW", "SA",
    "SC_BODY", "SENSOR", "STARTRACKER", "TAM"];

impl FrameName {
    /// A name of a kind that is not allowed here stays as it is.
    pub fn read(name: String, allowed: &[FrameKind]) -> Self {
        let (kind, spelling) = if let Some(known) = celestial_frame(&name) { (FrameKind::Celestial, known) }
            else if ORBIT.contains(&name.as_str()) { (FrameKind::Orbit, name.clone()) }
            else if let Some(known) = equipment(&name) { (FrameKind::Spacecraft, known) }
            else { (FrameKind::Unknown, name.clone()) };
        if allowed.contains(&kind) { Self { name: spelling, kind } } else { Self { name, kind: FrameKind::Unknown } }
    }
}

impl Center {
    pub fn new(name: &str) -> Self {
        let center = Self { name: name.to_string(), known: false };
        Self { known: center.body().is_some(), ..center }
    }
}

fn equipment(name: &str) -> Option<String> {
    let equipment = EQUIPMENT.iter().find(|e| name.starts_with(*e))?;
    let label = &name[equipment.len()..];
    Some(match label.strip_prefix('_').unwrap_or(label) { "" => equipment.to_string(), label => format!("{equipment}_{label}") })
}

/// Orekit's name of a frame tied to the stars or to a celestial body.
pub fn celestial_frame(name: &str) -> Option<String> {
    const NAMES: [&str; 14] = ["EME2000", "J2000", "GCRF", "GRC", "GTOD", "ICRF", "ITRF", "MCI", "TDR", "TEME", "TOD", "FIXED_EARTH", "WGS84", "TOD_EARTH"];
    const VERSIONS: [i32; 13] = [1988, 1989, 1990, 1991, 1992, 1993, 1994, 1996, 1997, 2000, 2005, 2008, 2014];
    if NAMES.contains(&name) { return Some(name.to_string()); }
    let year: i32 = name.strip_prefix("ITRF")?.parse().ok()?;
    let long = if (88..100).contains(&year) { year + 1900 } else { year };
    // other spellings of a year, such as +2014, are not names of frames
    let known = (VERSIONS.contains(&long) || long == 2020) && (long != year || name.len() == 8);
    known.then(|| format!("ITRF{long}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Of two names that begin alike the longer one counts.
    #[test]
    fn longer_names_first() {
        for (i, a) in EQUIPMENT.iter().enumerate() { assert!(EQUIPMENT[i + 1..].iter().all(|b| !b.starts_with(a)), "{a}"); }
    }
}
