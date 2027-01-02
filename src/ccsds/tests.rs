use super::*;
use crate::time::Utc;

const HEADER: &str = "CREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\n";

fn utc() -> Utc { Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap() }

fn opm() -> String {
    format!("CCSDS_OPM_VERS = 3.0\n{HEADER}OBJECT_NAME = A\nOBJECT_ID = 2020-001A\nCENTER_NAME = EARTH\nREF_FRAME = GCRF\nTIME_SYSTEM = UTC\nEPOCH = 2020-01-01T00:00:00\n\
        X = 7000 [km]\nY = 0\nZ = 0\nX_DOT = 0\nY_DOT = 7.5\nZ_DOT = 0\nMAN_EPOCH_IGNITION = 2020-01-01T01:00:00\nMAN_DURATION = 10\nMAN_DELTA_MASS = -1\n\
        MAN_REF_FRAME = RTN\nMAN_DV_1 = 0\nMAN_DV_2 = 0.001\nMAN_DV_3 = 0\n")
}

fn tdm() -> String {
    format!("CCSDS_TDM_VERS = 2.0\n{HEADER}META_START\nTIME_SYSTEM = TAI\nPARTICIPANT_1 = A\nRANGE_UNITS = km\nMETA_STOP\nDATA_START\nRANGE = 2020-01-01T00:00:00 1.5\n\
        ANGLE_1 = 2020-01-01T00:00:00.5 180\nDATA_STOP\n")
}

fn aem() -> String {
    format!("CCSDS_AEM_VERS = 2.0\n{HEADER}META_START\nOBJECT_NAME = A\nOBJECT_ID = 2020-001A\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\nTIME_SYSTEM = TAI\n\
        START_TIME = 2020-01-01T00:00:00\nSTOP_TIME = 2020-01-01T00:01:00\nATTITUDE_TYPE = QUATERNION\nMETA_STOP\nDATA_START\n\
        2020-01-01T00:00:00 0 0 0 1\n2020-01-01T00:01:00 1 0 0 0\nDATA_STOP\n")
}

fn ocm() -> String {
    format!("CCSDS_OCM_VERS = 3.0\n{HEADER}META_START\nTIME_SYSTEM = TAI\nEPOCH_TZERO = 2020-01-01T00:00:00\nMETA_STOP\nTRAJ_START\nTRAJ_TYPE = CARTPV\n\
        60.0 7000 0 0 0 7.5 0\nTRAJ_STOP\nCOV_START\nCOV_TYPE = CARTP\nCOV_ORDERING = UTM\n0 1 2 3 4 5 6\nCOV_STOP\nMAN_START\nMAN_ID = M\nMAN_DEVICE_ID = E\n\
        MAN_COMPOSITION = TIME_RELATIVE, DEPLOY_ID, MAN_DURA, THR_INTERP\n0 CUBE 5 ON\nMAN_STOP\n")
}

fn acm() -> String {
    format!("CCSDS_ACM_VERS = 2.0\n{HEADER}META_START\nOBJECT_NAME = A\nTIME_SYSTEM = TAI\nEPOCH_TZERO = 2020-01-01T00:00:00\nMETA_STOP\nATT_START\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\n\
        NUMBER_STATES = 6\nATT_TYPE = EULER_ANGLES\nRATE_TYPE = ANGVEL\nEULER_ROT_SEQ = ZYX\n0 0 0 0 0 0 1\n10 10 0 0 0 0 1\nATT_STOP\nMAN_START\nMAN_PURPOSE = X\nMAN_BEGIN_TIME = 60\nMAN_STOP\n")
}

type Outcome = Result<(), String>;

#[test]
fn orbit_with_a_manoeuvre() -> Outcome {
    let m = Opm::parse(opm().as_bytes(), &utc(), Defaults { mu: 3.986e14, mass: 1000.0 })?;
    let (_, [p, v, a]) = m.segments[0].state().ok_or("no state")?;
    assert_eq!((p, v, a), ([7.0e6, 0.0, 0.0], [0.0, 7500.0, 0.0], [0.0; 3]));
    assert_eq!(m.segments[0].maneuvers[0].number("MAN_DV_2"), Some(1.0));
    // an acceleration with some of its components only
    let some = Opm::parse(opm().replace("Z_DOT = 0\n", "Z_DOT = 0\nX_DDOT = 0.001\n").as_bytes(), &utc(), Defaults { mu: 3.986e14, mass: 1000.0 })?;
    let (_, [_, _, a]) = some.segments[0].state().ok_or("no state")?;
    assert!(a[0] == 1.0 && a[1].is_nan() && a[2].is_nan());
    let text = m.write(&utc())?;
    assert!(text.contains("X                  = 7000.0\n") && text.contains("MAN_EPOCH_IGNITION = 2020-01-01T01:00:00.000\n"), "{text}");
    // an unfinished manoeuvre at the end is left out
    let unfinished = Opm::parse(opm().replace("MAN_DV_3 = 0\n", "").as_bytes(), &utc(), Defaults { mu: 3.986e14, mass: 1000.0 })?;
    assert_eq!(unfinished.segments[0].maneuvers.len(), 0);
    Ok(())
}

#[test]
fn frames_by_name() {
    let (mut tree, mut names) = (crate::frames::Tree::new(&utc()), Names::default());
    let all = [FrameKind::Celestial, FrameKind::Orbit, FrameKind::Spacecraft];
    let mut ask = |center: &str, name: &str| names.centered(&mut tree, Some(&Center::new(center)), Some(&FrameName::read(name.into(), &all))).map_err(|e| e.to_string());
    assert_eq!(ask("EARTH", "GCRF"), Ok(crate::frames::Tree::GCRF));
    assert_eq!(ask("EARTH", "ICRF"), Ok(crate::frames::Tree::GCRF));
    assert_eq!(ask("EARTH", "J2000"), ask("EARTH", "EME2000"));
    for (center, name, error) in [("EARTH", "RTN", "frame RTN is not valid in this CCSDS file context"), ("EARTH", "SC_BODY_1", "frame SC_BODY_1 is not valid in this CCSDS file context"),
        ("CERES", "GCRF", "no data loaded for celestial body CERES"), ("EARTH", "TOD", "no IERS conventions have been set before parsing"), ("MOON", "GCRF", "no ephemeris of the celestial bodies")] {
        assert_eq!(ask(center, name), Err(error.into()));
    }
}

/// The TLE parameters that Orekit starts with are not values of the message.
#[test]
fn mean_elements_without_tle() -> Outcome {
    let elements = "SEMI_MAJOR_AXIS = 6800\nECCENTRICITY = 0.001\nINCLINATION = 3\nRA_OF_ASC_NODE = 81\nARG_OF_PERICENTER = 249\nMEAN_ANOMALY = 150\n";
    let text = opm().replace("OPM", "OMM").replace("EPOCH = ", "MEAN_ELEMENT_THEORY = X\nEPOCH = ");
    let text = format!("{}{elements}COMMENT mass\nMASS = 300\nUSER_DEFINED_MODEL = A\n", &text[..text.find("X = 7000").ok_or("no state")?]);
    let m = Omm::parse(text.as_bytes(), &utc(), Defaults { mu: 3.986e14, mass: 1000.0 })?;
    assert!(m.segments[0].tle.is_none() && m.segments[0].user.is_some() && m.segments[0].mass == 300.0);
    Ok(())
}

#[test]
fn observations() -> Outcome {
    let m = Tdm::parse(tdm().as_bytes(), &utc())?;
    assert_eq!(m.segments[0].values, [1500.0, std::f64::consts::PI]);
    assert!(m.write(&utc())?.contains("ANGLE_1                       = 2020-01-01T00:00:00.500 180.0\n"));
    assert_eq!(Tdm::parse(tdm().replace("DATA_STOP\n", "").as_bytes(), &utc())?.segments.len(), 0);
    assert!(Tdm::parse(tdm().replace("UNITS = km", "UNITS = mi").as_bytes(), &utc()).is_err());
    Ok(())
}

#[test]
fn attitudes() -> Outcome {
    let m = Aem::parse(aem().as_bytes(), &utc())?;
    let start = m.segments[0].series.epochs[0];
    let middle = m.attitude("2020-001A", start.shifted(30.0))?.ok_or("no attitude")?;
    assert!((middle.rotation.angle() - std::f64::consts::FRAC_PI_2).abs() < 1e-12, "{middle:?}");
    assert!(m.attitude("2020-001A", start.shifted(61.0))?.is_none() && m.attitude("B", start).is_err());
    Ok(())
}

#[test]
fn tables_of_an_orbit() -> Outcome {
    let m = Ocm::parse(ocm().as_bytes(), &utc(), 3.986e14)?;
    assert!(Ocm::parse(ocm().as_bytes(), &utc(), f64::NAN).is_err());
    let leaps = utc();
    let of_center = Ocm::parse(ocm().as_bytes(), Times { gm: Some(&|body| if body == crate::bodies::Center::Earth { 4e14 } else { f64::NAN }), ..(&leaps).into() }, f64::NAN)?;
    assert_eq!(of_center.mu, 4e14);
    let zero = m.metadata.date("EPOCH_TZERO").ok_or("no date")?;
    assert_eq!((m.trajectories[0].epochs[0], m.trajectories[0].row(0)), (zero.shifted(60.0), Some(&[7.0e6, 0.0, 0.0, 0.0, 7500.0, 0.0][..])));
    // the upper half by rows becomes the lower half by rows
    assert_eq!(m.covariances[0].values, [1.0e6, 2.0e6, 4.0e6, 3.0e6, 5.0e6, 6.0e6]);
    let burn = &m.maneuvers[0];
    assert_eq!((burn.column("THR_INTERP"), &burn.values[..], &burn.deployed[..]), (Some(1), &[5.0, 1.0][..], &["CUBE".to_string()][..]));
    Ok(())
}

#[test]
fn history_of_an_attitude() -> Outcome {
    let m = Acm::parse(acm().as_bytes(), &utc())?;
    let start = m.metadata.date("EPOCH_TZERO").ok_or("no date")?;
    let turned = m.attitude(start.shifted(5.0))?.ok_or("no attitude")?;
    assert!((turned.rotation.angle().to_degrees() - 5.0).abs() < 1e-12, "{turned:?}");
    assert_eq!((m.attitudes[0].epochs[1], m.maneuvers[0].number("MAN_BEGIN_TIME")), (start.shifted(10.0), Some(60.0)));
    // what is missing is 0, and what is too much is left out
    let other = Acm::parse(acm().replace("MAN_BEGIN_TIME = 60\n", "").replace("10 10 0 0 0 0 1", "10 10 0 0 0 0 1 2").as_bytes(), &utc())?;
    assert_eq!((other.maneuvers[0].number("MAN_BEGIN_TIME"), &other.attitudes[0].values), (Some(0.0), &m.attitudes[0].values));
    Ok(())
}

#[test]
fn messages_in_a_message() -> Outcome {
    let header = "<header><CREATION_DATE>2020-01-01T00:00:00</CREATION_DATE><ORIGINATOR>X</ORIGINATOR></header>";
    let one = format!("<tdm id=\"CCSDS_TDM_VERS\" version=\"2.0\">{header}<body><segment><metadata><TIME_SYSTEM>TAI</TIME_SYSTEM><PARTICIPANT_1>A</PARTICIPANT_1></metadata>\
        <data><observation><EPOCH>2020-01-01T00:00:00</EPOCH><ANGLE_1>1</ANGLE_1></observation></data></segment></body></tdm>");
    let read = |text: String| Ndm::parse(text.as_bytes(), &utc(), Defaults { mu: 3.986e14, mass: 1000.0 });
    let m = read(format!("<?xml version=\"1.0\"?>\n<ndm><COMMENT>a</COMMENT>{one}{one}</ndm>"))?;
    assert_eq!((m.comments.len(), m.messages.len()), (1, 2));
    assert!(matches!(&m.messages[1], File::Tdm(t) if t.segments.len() == 1));
    assert!(read(format!("<?xml version=\"1.0\"?>\n<ndm>{one}{}</ndm>", one.replace("TAI", "NONE"))).is_err());
    Ok(())
}

/// A message that was written, in either format, has all it had before: it is written again with the same bytes.
#[test]
fn written_messages_are_read_again() -> Outcome {
    let all = Defaults { mu: 3.986e14, mass: 1000.0 };
    type Read = fn(&[u8], Defaults) -> Result<Box<dyn Message>, String>;
    let kinds: [(String, Read); 5] = [
        (opm(), |text, all| Ok(Box::new(Opm::parse(text, &utc(), all)?))), (tdm(), |text, _| Ok(Box::new(Tdm::parse(text, &utc())?))),
        (aem(), |text, _| Ok(Box::new(Aem::parse(text, &utc())?))), (ocm(), |text, all| Ok(Box::new(Ocm::parse(text, &utc(), all.mu)?))),
        (acm(), |text, _| Ok(Box::new(Acm::parse(text, &utc())?))),
    ];
    for (text, read) in kinds {
        let m = read(text.as_bytes(), all)?;
        for style in [Style::TEXT, Style { column: 45, ..Style::TEXT }, Style::XML, Style { units: false, offset: 100.0, ..Style::XML }] {
            let written = m.write_as(style, &utc())?;
            assert_eq!(written.starts_with("<?xml"), style.xml);
            assert_eq!(read(written.as_bytes(), all)?.write_as(Style::XML, &utc())?, m.write_as(Style::XML, &utc())?, "{written}");
        }
    }
    let odd = Opm::parse(opm().replace("OBJECT_NAME = A", "OBJECT_NAME = A & B").as_bytes(), &utc(), all)?;
    assert!(odd.write(&utc()).is_ok() && odd.write_as(Style::XML, &utc()).is_err());
    Ok(())
}

#[test]
fn cut_messages_give_errors_or_results_without_panic() {
    let all = Defaults { mu: 3.986e14, mass: 1000.0 };
    for text in [opm(), tdm(), aem(), ocm(), acm()] {
        for n in 0..text.len() {
            let cut = &text.as_bytes()[..n];
            let _ = (Opm::parse(cut, &utc(), all), Omm::parse(cut, &utc(), all), Cdm::parse(cut, &utc()), Tdm::parse(cut, &utc()), Aem::parse(cut, &utc()), Apm::parse(cut, &utc()), Ocm::parse(cut, &utc(), 1.0), Acm::parse(cut, &utc()));
        }
    }
}

#[test]
fn places_of_messages_and_what_a_user_defines() -> Outcome {
    let all = Defaults { mu: 3.986e14, mass: 1000.0 };
    assert_eq!((File::Acm(Acm::parse(acm().as_bytes(), &utc())?).kind(), File::Ocm(Ocm::parse(ocm().as_bytes(), &utc(), all.mu)?).kind()), (7, 6));
    let m = Opm::parse((opm() + "COMMENT about it\nUSER_DEFINED_X = 1\n").as_bytes(), &utc(), all)?;
    assert_eq!(m.segments[0].user.as_ref().ok_or("nothing")?.notes.lines, ["about it"]);
    Ok(())
}
