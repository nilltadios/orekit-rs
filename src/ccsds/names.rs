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

/// Name of the frame of a covariance, which can also be tied to the orbit or the spacecraft.
pub fn covariance_frame(name: String) -> String {
    const EQUIPMENT: [&str; 17] = ["ACC", "ACTUATOR", "AST", "CSS", "DSS", "ESA", "GYRO_FRAME", "GYRO", "IMU_FRAME", "INSTRUMENT", "MTA", "RW", "SA",
        "SC_BODY", "SENSOR", "STARTRACKER", "TAM"];
    if let Some(known) = celestial_frame(&name) { return known; }
    let Some(equipment) = EQUIPMENT.iter().find(|e| name.starts_with(*e)) else { return name };
    let label = &name[equipment.len()..];
    match label.strip_prefix('_').unwrap_or(label) { "" => equipment.to_string(), label => format!("{equipment}_{label}") }
}

