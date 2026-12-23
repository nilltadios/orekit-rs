"""What each slide says. `proof` holds patterns that must occur in the Java output of the finding, so that no number here
can drift from what Orekit prints. Tones: "bad" is what Orekit returns, "ok" the expected value, "ink" neither."""

P = "src/main/java/org/orekit/"
H = "hipparchus:"
BAD, OK, INK = "bad", "ok", "ink"

GROUPS = [("wrong", "Wrong results"), ("input", "Damaged or missing data accepted"), ("fail", "NaN, exceptions and failures"), ("small", "Small or internal")]

SLIDES = []


def slide(id, group, area, short, title, what, scope, fig, proof, code=None, note=None):
    SLIDES.append(dict(id=id, group=group, area=area, short=short, title=title, what=what, scope=scope, fig=fig, proof=proof, code=code, note=note))


def pair(title, *items): return dict(kind="pair", title=title, items=items)
def table(title, head, *rows): return dict(kind="table", title=title, head=head, rows=rows)
def bars(title, *rows, log=False, legend=None): return dict(kind="bars", title=title, rows=rows, log=log, legend=legend)
def line(title, series, xticks, unit="", marks=(), step=False, zero=False): return dict(kind="line", title=title, series=series, xticks=xticks, unit=unit, marks=marks, step=step, zero=zero)


# ---------------------------------------------------------------- wrong results

slide("F33", "wrong", "Satellite navigation", "GNSS factory propagator: 2,592 km off after 2 h",
      "A GNSS propagator made through a message’s factory is 2,592 km off after two hours",
      ["The propagator from `new GNSSPropagator<>(message.factory(inertial, bodyFixed))` gets the mean motion correction Δn₀ also as its rate, `deltaN0Dot`.",
       "For a GPS message with Δn₀ = 3.79·10⁻⁹ rad/s and no rate, it drifts away from the propagator made from the message itself."],
      "Anything that starts from `GNSSOrbitalElements.factory`, since all of it gets the same elements.",
      line("Distance between the two propagators (km)", [("from the factory", BAD, [(900, 40), (3600, 646), (7200, 2592)])],
           [(0, "0"), (1800, "30 min"), (3600, "1 h"), (5400, "1 h 30"), (7200, "2 h")], zero=True),
      [r"after 900 s: 40 km", r"after 3600 s: 646 km", r"after 7200 s: 2592 km", r"deltaN0Dot = 3\.79"],
      (P + "propagation/analytical/gnss/data/GNSSOrbitalElements.java", 467, 471, [469]))

slide("F30", "wrong", "Satellite navigation", "Geostationary BeiDou positions: 700–850 km off",
      "Positions of geostationary BeiDou satellites are hundreds of kilometres off",
      ["Two messages of C01 with reference times one hour apart should describe nearly the same orbit. Their positions differ by 703 km and 850 km. For C06, which is not geostationary, it is 0.8 m.",
       "The BeiDou interface document has other equations for geostationary satellites, with a rotation of 5°."],
      "Geostationary BeiDou satellites (D2 messages).",
      bars("Distance between positions from two messages, one hour apart (m)",
           ("C01, geostationary, as computed", 703418.1, BAD, "703 km"), ("the same, one hour later", 849719.6, BAD, "850 km"),
           ("C01 with the 5° rotations", 0.4, OK, "0.4 m"), ("C06, not geostationary", 0.8, INK, "0.8 m"), log=True),
      [r"C01.*0 s after the first: positions differ by 703418\.1 m, by 0\.4 m", r"differ by 849719\.6 m", r"C06.*differ by 0\.8 m"],
      (P + "propagation/analytical/gnss/GNSSPropagator.java", 332, 334, [333]),
      note="The geostationary equations used for the 0.4 m were written from memory, not checked against the BeiDou document. The agreement between the two messages supports them.")

slide("F31", "wrong", "Satellite navigation", "GLONASS: up to 439 km jump at midnight in Moscow",
      "GLONASS positions jump by up to 439 km at midnight in Moscow",
      ["Each message of `brdc0130.22g` was propagated to the next one of the same satellite, at most 30 minutes later. Normally they agree within metres. With midnight in Moscow (21:00 UTC) in between, they do not."],
      "Every GLONASS propagation that crosses 21:00 UTC.",
      bars("Distance to the next message (m)",
           ("same day, median of 1,047 pairs", 1.9, OK, "1.9 m"), ("across midnight, smallest of 23", 196e3, BAD, "196 km"), ("across midnight, largest of 23", 439e3, BAD, "439 km"), log=True),
      [r"median distance to it 1\.9 m for 1047 pairs; 196 to 439 km for the 23 pairs"],
      (P + "propagation/numerical/GLONASSNumericalPropagator.java", 513, 521, [517, 521]))

slide("F35", "wrong", "Satellite navigation", "GPS messages before 22 Aug 1999 moved by 19.6 years",
      "RINEX messages from before 22 August 1999 are moved by 19.6 years or more",
      ["The file states the year in full, but `GNSSDate` takes every week number below 1024 for a truncated one and adds multiples of 1024 weeks.",
       "How far the date moves also depends on the last date in the Earth orientation data that is loaded."],
      "Navigation files from before the first GPS week rollover.",
      pair("Clock date of a GPS message in week 965", ("in the file", "1998-07-05", OK, ""), ("as read", "2037-10-03", BAD, "with Earth orientation data to January 2028")),
      [r"dated 1998-07-05, week 965, as read: clock date 2037-10-03"],
      (P + "time/GNSSDate.java", 208, 213, [210, 211, 212]))

slide("F15", "wrong", "Orbits", "Brouwer-Lyddane: tens of kilometres off",
      "Brouwer-Lyddane positions are tens of kilometres off",
      ["Compared with a numerical integration of the same zonal terms, from osculating elements at 7,200 km perigee, 97° inclination and e = 0.002. With e = 0.3 it is 20 km off.",
       "Its velocity differs from the derivative of its position by up to 55 m/s. This shrinks 1000 times when the zonal terms do, so the error is of first order in J₂. For 264 of 1,000 random orbits with e < 0.002, no mean elements are found within 200 iterations."],
      "All uses of `BrouwerLyddanePropagator`. These formulas date from commit `adf66daf2` (2024-09-23).",
      bars("Distance to the numerical integration (m)",
           ("after 600 s", None, None, None), ("Brouwer-Lyddane", 29266, BAD, "29,266"), ("Eckstein-Hechler", 61, OK, "61"),
           ("after 3,000 s", None, None, None), ("Brouwer-Lyddane", 28861, BAD, "28,861"), ("Eckstein-Hechler", 80, OK, "80"),
           ("after 20,000 s", None, None, None), ("Brouwer-Lyddane", 22024, BAD, "22,024"), ("Eckstein-Hechler", 60, OK, "60"), log=True),
      [r"after\s+600 s: Brouwer-Lyddane 29266 m, Eckstein-Hechler 61 m", r"after\s+3000 s: Brouwer-Lyddane 28861 m, Eckstein-Hechler 80 m",
       r"after 20000 s: Brouwer-Lyddane 22024 m, Eckstein-Hechler 60 m", r"up to 55 m/s", r"up to 0\.055 m/s", r"264 of 1000", r"e = 0\.300.*after\s+600 s: Brouwer-Lyddane 19980 m"])

slide("F44", "wrong", "Time and frames", "C04 files at 12h: UT1 one second off after a leap second",
      "With C04 files sampled at 12h UTC, UT1 is one second off for twelve hours after a leap second",
      ["With `eopc04.15` from Orekit’s tests, UT1−UTC stays at its value from before the leap second until noon."],
      "The half day after a leap second. One second of UT1 is about 460 m at the equator.",
      line("UT1−UTC around the leap second of 2015-06-30 (s)",
           [("C04, values at 12h", BAD, [(-0.999, -0.6766), (1, -0.6767), (6, -0.6768), (11.9, -0.6769), (12, -0.6769, 0), (12, 0.3231, 0), (12.1, 0.3231)]),
            ("finals2000A", OK, [(-0.999, -0.6766), (0, -0.6766, 0), (0, 0.3233, 0), (1, 0.3233), (6, 0.3232), (11.9, 0.3231), (12.1, 0.3231)])],
           [(0, "0h, 1 July"), (6, "6h"), (12, "12h")]),
      [r"T23:00:01\.000 UT1-UTC -0\.6766 s.*-0\.6766 s from finals", r"T01:00:00\.000 UT1-UTC -0\.6767 s.*0\.3233 s", r"T06:00:00\.000 UT1-UTC -0\.6768 s.*0\.3232 s",
       r"T11:54:00\.000 UT1-UTC -0\.6769 s.*0\.3231 s", r"T12:06:00\.000 UT1-UTC 0\.3231 s.*0\.3231 s"],
      (P + "frames/EOPHistory.java", 405, 410, [410]))

slide("F7", "wrong", "Time and frames", "Field version: UT1 one second off during a leap second",
      "UT1 is one second off during a leap second in the field version",
      ["At 2016-12-31T23:59:60.5, `UT1Scale.offsetFromTAI` gives different results for an `AbsoluteDate` and for a `FieldAbsoluteDate`, which is used for automatic differentiation.",
       "The first compares the date with one second before the next entry, the second with the entry itself."],
      "During a leap second. One second of UT1 is about 460 m at the equator.",
      pair("UT1−TAI at 2016-12-31T23:59:60.5 (s)", ("AbsoluteDate", "−36.4087", OK, ""), ("FieldAbsoluteDate", "−37.4087", BAD, "")),
      [r"23:59:60\.500.*UT1-TAI: -36\.4087\d+ and -37\.4087"],
      (P + "frames/EOPHistory.java", 468, 474, [472]))

slide("F4", "wrong", "Time and frames", "Blank rows of finals2000A.all read as zeros",
      "Blank rows at the end of finals2000A.all are read as zeros",
      ["IERS files list future dates whose values are still blank. `RapidDataAndPredictionColumnsLoader` turns them into UT1−UTC = 0 and pole = 0.",
       "Interpolation spreads this into the last valid days: −0.291 s at noon on 2 December, between daily values of −0.2738 and −0.2740."],
      "Dates from about a day and a half before the end of the predictions. `getEopDataType` returns UNKNOWN on the blank days, but UT1 and transforms give no warning.",
      line("UT1−UTC at the end of the file of December 2026 (s)",
           [("UT1−UTC", BAD, [(2, -0.273820), (2.5, -0.291052), (3, -0.274026), (3.5, -0.137026), (4, 0.0)])],
           [(2, "2 Dec 2027"), (3, "3 Dec"), (4, "4 Dec")], marks=[(3, "last row with data")]),
      [r"12-02T00:00:00\.000 UT1-UTC = -0\.273820", r"12-02T12:00:00\.000 UT1-UTC = -0\.291052", r"12-03T00:00:00\.000 UT1-UTC = -0\.274026",
       r"12-03T12:00:00\.000 UT1-UTC = -0\.137026", r"12-04T00:00:00\.000 UT1-UTC = 0\.000000 s, type UNKNOWN"])

slide("F40", "wrong", "Time and frames", "Rotation rate between ITRF versions: wrong sign",
      "The angular velocity between ITRF realizations has the wrong sign",
      ["A point fixed on the equator of ITRF-2014 moves in ITRF-93. Its transformed velocity does not match the change of its transformed position over a year.",
       "`getRotationRate` gives (−0.11, −0.19, 0.07) mas/yr, two rotations one year apart give (0.11, 0.19, −0.07)."],
      "Velocities between ITRF realizations whose transformation has rotation rates. Positions are not affected.",
      bars("Velocity of the point in ITRF-93 (mm/yr)",
           ("x", None, None, None), ("transformed velocity", -2.80, BAD, "−2.80"), ("change of position", -2.80, OK, "−2.80"),
           ("y", None, None, None), ("transformed velocity", -2.26, BAD, "−2.26"), ("change of position", 2.06, OK, "2.06"),
           ("z", None, None, None), ("transformed velocity", -8.38, BAD, "−8.38"), ("change of position", 3.38, OK, "3.38")),
      [r"velocity \{-2\.79\d*; -2\.26\d*; -8\.37\d*\} mm/yr, change of position over one year \{-2\.79\d*; 2\.06\d*; 3\.37\d*\}", r"getRotationRate \{-0\.11; -0\.19; 0\.07\}"],
      (P + "frames/HelmertTransformation.java", 628, 632, [631, 632]))

slide("F41", "wrong", "Time and frames", "Local orbital frames: wrong rate without acceleration",
      "Local orbital frames built without acceleration have the wrong angular velocity",
      ["A zero acceleration counts as unknown, and every frame type then gets the angular velocity of the position. That is right for QSW only; TNW and VNC follow the velocity.",
       "For ENU the vertical component is 0 instead of 1.327·10⁻³ rad/s."],
      "Velocities in these frames. Rotations are not affected.",
      bars("Angular velocity, e = 0.3, true anomaly 1.2 rad (10⁻⁴ rad/s)",
           ("TNW", None, None, None), ("getRotationRate", 8.940064, BAD, "8.940"), ("from two rotations", 7.581309, OK, "7.581"),
           ("VNC", None, None, None), ("getRotationRate", 8.940064, BAD, "8.940"), ("from two rotations", 7.581309, OK, "7.581"),
           ("QSW", None, None, None), ("getRotationRate", 8.940064, INK, "8.940"), ("from two rotations", 8.940064, OK, "8.940")),
      [r"TNW, e = 0\.3, acceleration zero : getRotationRate \{-0; -0; 0\.0008940064\}, from two rotations \{0; -0; 0\.0007581309\}",
       r"VNC, e = 0\.3, acceleration zero : getRotationRate \{-0; 0\.0008940064; 0\}", r"QSW, e = 0\.3, acceleration zero", r"ENU, e = 0\.3, acceleration zero.*0\.001327283"],
      (P + "frames/LOF.java", 384, 392, [389, 390]))

slide("F39", "wrong", "Time and frames", "getPZ9011 ignores its arguments after the first call",
      "getPZ9011 ignores its arguments after the first call",
      ["The frame is stored under one key for all conventions and both kinds of Earth orientation data. A second call with other arguments returns the first frame."],
      "Programs that ask for PZ-90.11 with more than one set of arguments.",
      table("Two calls in a row", ["Call", "Frame returned"],
            [("getPZ9011(IERS_2010, true)", INK), ("ITRF-2008, IERS 2010, simple EOP", OK)], [("getPZ9011(IERS_1996, false)", INK), ("the same object: ITRF-2008, IERS 2010, simple EOP", BAD)]),
      [r"same object true; parent of the second: ITRF-2008/CIO/2010"],
      (P + "frames/AbstractFrames.java", 649, 659, [654, 655]))

slide("F46", "wrong", "Propagation", "Two impulses at the final date: only one is done",
      "Of two impulses at the final date, only the first is done",
      ["Two `ImpulseManeuver` with the same date are both done when the propagation goes on after that date. When it ends there, only the first is.",
       "The second is also missing if the same propagator then goes on to a later date."],
      "Several impulses at one date at which a propagation ends.",
      pair("Mass after two impulses of 0.17 kg, from 500 kg", ("propagated past the date", "499.660 kg", OK, ""), ("propagated to the date, then on", "499.830 kg", BAD, "one impulse is missing")),
      [r"propagated to 2000\.0 s.*499\.6602\d+ kg at 3000", r"propagated to 1000\.0 s.*499\.8300\d+ kg at 3000"])

slide("F47", "wrong", "Propagation", "Ephemeris at an impulse: state before or after, by length",
      "At the date of an impulse, an ephemeris gives the state before or after it, depending on its length",
      ["`DenseOutputModel.getInterpolatedState` returns the first step it meets that contains the date. Its search depends on the number of steps, and two steps share that date."],
      "Ephemerides generated through an impulse, at the exact date of the impulse.",
      table("Mass at the date of an impulse from 500 to 483.29 kg", ["Length of the ephemeris", "Mass", "State"],
            [("600 s", INK), ("483.29 kg", INK), ("after", INK)], [("3,600 s", INK), ("500.00 kg", INK), ("before", BAD)],
            [("15,600 s", INK), ("483.29 kg", INK), ("after", INK)], [("30,600 s", INK), ("500.00 kg", INK), ("before", BAD)]),
      [r"of 600\.0 s.*: 483\.29", r"of 3600\.0 s.*: 500\.0", r"of 15600\.0 s.*: 483\.29", r"of 30600\.0 s.*: 500\.0"])

slide("F72", "wrong", "Propagation", "Transition matrices ignore how an impulse depends on the state",
      "State transition matrices ignore how an impulse depends on the state",
      ["The matrix over 8,000 s, with an impulse of 100 m/s, was compared with the differences between propagations.",
       "It is right if the direction and the date of the impulse are fixed. If the impulse follows the velocity, or is set off at a node, a change of the start also changes the impulse. No warning is given."],
      "Orbit determination and covariances across impulses that depend on the orbit.",
      bars("Largest error of the matrix, position by position (% of its largest value)", ("fixed direction and date", 0.0000031, OK, "0.000003 %"), ("along the velocity", 0.29, BAD, "0.29 %"), ("at the ascending node", 9.4, BAD, "9.4 %")),
      [r"fixed direction, fixed date: off by 3\.1e-08", r"along the velocity, fixed date: off by 2\.9e-03", r"at the ascending node: off by 9\.4e-02"],
      (P + "forces/maneuvers/ImpulseManeuver.java", 266, 271, [270]))

slide("F74", "wrong", "Propagation", "Transition matrices wrong with sunlight and shadow",
      "State transition matrices are wrong with sunlight pressure and the Earth’s shadow",
      ["A satellite of 500 kg and 5 m² at 7,000 km, for one day, with `SolarRadiationPressure` (default) and `ConicallyShadowedLightFluxModel` (conical). The matrix was compared with the differences between propagations.",
       "The trajectories themselves are right. The derivative of the lighting ratio is wrong within about a centimetre of the edges of the shadow. It was not shown that this causes the whole error."],
      "Orbit determination and covariances with sunlight pressure in low orbits.",
      table("Error of the matrix, position by position (relative to its largest value)", ["Tolerance", "No sunlight", "Default model", "Conical model"],
            [("1 m", INK), ("4·10⁻⁶", OK), ("1.5·10⁻⁴", BAD), ("36", BAD)], [("1 mm", INK), ("7·10⁻⁹", OK), ("1.4·10⁻⁴", BAD), ("140", BAD)], [("0.01 mm", INK), ("1.1·10⁻⁸", OK), ("2.7·10⁻⁵", BAD), ("21", BAD)]),
      [r"no sunlight, tolerance 1e\+00 m: .* off by 4\.0e-06", r"no sunlight, tolerance 1e-03 m: .* off by 6\.6e-09", r"no sunlight, tolerance 1e-05 m: .* off by 1\.1e-08",
       r"SolarRadiationPressure, tolerance 1e\+00 m: .* off by 1\.5e-04", r"SolarRadiationPressure, tolerance 1e-03 m: .* off by 1\.4e-04", r"SolarRadiationPressure, tolerance 1e-05 m: .* off by 2\.7e-05",
       r"ConicallyShadowedLightFluxModel, tolerance 1e\+00 m: .* off by 3\.6e\+01", r"ConicallyShadowedLightFluxModel, tolerance 1e-03 m: .* off by 1\.4e\+02", r"ConicallyShadowedLightFluxModel, tolerance 1e-05 m: .* off by 2\.1e\+01",
       r"1e-02 m inside the penumbra from the edge of the umbra .* -3\.763e-05 /m by SolarRadiationPressure, 1\.031e-07 /m by Conically.*expected 1\.496e-08", r"1e\+00 m inside the penumbra from the edge of the umbra .* 1\.404e-07 /m by SolarRadiationPressure, 1\.497e-07"])

slide("F73", "wrong", "Propagation", "Asking for matrices can change the trajectory",
      "Asking for state transition matrices can change the trajectory",
      ["The central attraction μ of the orbit is larger by a millionth than that of the gravity field. The propagator uses each where it belongs.",
       "After `setupMatricesComputation` the gravity field takes the μ of the orbit, even if no parameter is selected."],
      "Propagations with matrices, if the orbit and the gravity field have different values of μ.",
      pair("μ of the gravity field (m³/s²)", ("without matrices", "3.986004415·10¹⁴", OK, ""), ("with matrices", "3.986008401·10¹⁴", BAD, "the satellite is 1.1 m away after a day")),
      [r"asked for: never; .* mu of the force models 3\.986004415E14 3\.98600840100", r"asked for: before; .* mu of the force models 3\.98600840100\d+E14 3\.98600840100", r"never; position after a day \{6,238,196\.608\d+; 1,790,436\.0497\d+; 2,601,407\.325", r"before; position after a day \{6,238,196\.124\d+; 1,790,436\.3844\d+; 2,601,408\.239"],
      (P + "propagation/numerical/NumericalPropagator.java", 735, 741, [741]))

slide("F76", "wrong", "Propagation", "BooleanDetector forgets its last event at an impulse",
      "The handler of a BooleanDetector starts over after every change of the state",
      ["An event is found at 100 s, and an impulse changes the state at 200 s. `RecallLastOccurrence` then no longer knows the event if it belongs to a `BooleanDetector`."],
      "Handlers that count or remember events of combined detectors, with impulses or other changes of the state.",
      pair("Last event, asked for after the impulse", ("on a DateDetector", "00:01:40", OK, "the event at 100 s"), ("on a BooleanDetector", "infinite past", BAD, "as if there had been no event")),
      [r"handler of a DateDetector: 2023-03-17T00:01:40", r"handler of a BooleanDetector: -5877490-03-03"],
      (P + "propagation/events/BooleanDetector.java", 230, 235, [231]))

slide("F23", "wrong", "Propagation", "Default tolerances: elements far less accurate",
      "With the default tolerances, integrating orbital elements is far less accurate than coordinates",
      ["A tolerance of 1 m applies to each step, and errors in the semi-major axis then grow along the orbit.",
       "The steps also become sensitive to rounding: two Earth frames that differ by about 10⁻¹⁶ rad led to results 53 m apart in equinoctial elements, and 0.02 mm in Cartesian coordinates."],
      "Numerical propagation in equinoctial elements, the default, with the default tolerance provider.",
      bars("Error after one day with gravity 36×36, e = 0.002 (m)",
           ("tolerance 1 m", None, None, None), ("equinoctial elements", 10180.8, BAD, "10,181"), ("Cartesian coordinates", 608.3, OK, "608"),
           ("tolerance 1 cm", None, None, None), ("equinoctial elements", 459.1, BAD, "459"), ("Cartesian coordinates", 0.6, OK, "0.6"), log=True),
      [r"CARTESIAN, tolerance 1\.0 m: 608\.3", r"CARTESIAN, tolerance 0\.01 m: 0\.6", r"EQUINOCTIAL, tolerance 1\.0 m: 10180\.8", r"EQUINOCTIAL, tolerance 0\.01 m: 459\.1", r"5\.3e\+01 m apart", r"1\.6e-05 m apart"])

slide("F20", "wrong", "Propagation", "Tolerance provider ignores the kind of angle",
      "The default tolerance provider ignores the kind of angle",
      ["`getTolerances(orbit, type, positionAngleType)` always uses the Jacobian for the true angle, whichever angle is integrated."],
      "Integration with mean or eccentric angles. Tolerances guide the step size, so the steps change, not the equations.",
      bars("Tolerance of the longitude argument at perigee, e = 0.7, dP = 10 m (10⁻⁶ rad)",
           ("mean", None, None, None), ("returned", 1.923077, BAD, "1.923"), ("from the Jacobian", 3.487243, OK, "3.487"),
           ("eccentric", None, None, None), ("returned", 1.923077, BAD, "1.923"), ("from the Jacobian", 2.064263, OK, "2.064"),
           ("true", None, None, None), ("returned", 1.923077, INK, "1.923"), ("from the Jacobian", 1.923077, OK, "1.923")),
      [r"MEAN.*: 1\.92307\d+E-6 rad.*: 3\.48724\d+E-6", r"ECCENTRIC.*: 1\.92307\d+E-6 rad.*: 2\.06426\d+E-6", r"TRUE.*: 1\.92307\d+E-6 rad.*: 1\.92307"],
      (P + "propagation/ToleranceProvider.java", 187, 191, [191]))

slide("F8", "wrong", "Propagation", "First step differs forward and backward",
      "The automatic first step differs between forward and backward integration",
      ["The backward solution of y′ = 1 + 10000 t² mirrors the forward one, so both should start with the same step."],
      "Backward integration with adaptive steps. Error control still applies, so this costs rejected steps rather than accuracy.",
      pair("Size of the first trial step", ("forward", "0.0194", OK, ""), ("backward", "0.0345", BAD, "")),
      [r"forward 0\.01939\d+, backward -0\.03448"],
      (H + "ode/org/hipparchus/ode/nonstiff/AdaptiveStepsizeIntegrator.java", 236, 243, [236, 240]))

slide("F9", "wrong", "Gravity and tides", "ICGEM 2.0: periodic terms counted several times",
      "In ICGEM 2.0 files, periodic terms can be counted several times, depending on line order",
      ["C₂₀ is valid from 2000 to 2010 and C₃₀ from 2003 to 2005. An annual term of 1.0·10⁻¹⁰ on C₂₀ is tripled if its line comes after the C₃₀ line."],
      "Fields in the ICGEM 2.0 format. EIGEN-6S, in orekit-data, is in the older 1.0 format and is not affected.",
      pair("Annual term of C₂₀ as evaluated", ("its line before C₃₀", "1.0·10⁻¹⁰", OK, ""), ("its line after C₃₀", "3.0·10⁻¹⁰", BAD, "")),
      [r"C30 line after it: C20 \+ 4\.8e-4 = 9\.9999\d+E-11", r"C30 line before it: C20 \+ 4\.8e-4 = 2\.9999\d+E-10"],
      (P + "forces/gravity/potential/ICGEMFormatReader.java", 557, 561, [560]))

slide("F53", "wrong", "Gravity and tides", "Geoid depends on the field’s reference radius",
      "The undulation of the geoid depends on the reference radius of the gravity field",
      ["The same field was given twice, the second time with its zonal terms converted to a reference radius 0.1 % larger. The undulation should not change."],
      "In usual cases the two radii differ by less than 1 m. In proportion, that is 0.1 to 0.2 mm of undulation.",
      pair("Undulation at 45° north from zonal terms (m)", ("radius 6,378,136 m", "−0.335", OK, ""), ("radius 6,384,515 m", "1.376", BAD, "the same field")),
      [r"6378136\.46 m: -0\.3353", r"6384514\.59646 m: 1\.3757"],
      (P + "models/earth/Geoid.java", 339, 349, [348, 349]))

slide("F51", "wrong", "Atmosphere", "Vienna grids jump at the prime meridian",
      "Vienna grids are not joined at the prime meridian",
      ["Between the last longitude of the file and the first, values are extrapolated from one side, so they jump at 0°.",
       "The VMF1 file of the tests gives 0.3204 m at 359.9° and 0.2920 m at 0°. The 5° VMF3 file gives 0.2396 and 0.2642 m."],
      "Stations just west of the prime meridian, within one grid step.",
      line("Zenith wet delay at latitude 7.5°, VMF1 (m)",
           [("VMF1", INK, [(355, .2719), (357.5, .2966), (358.75, .3090), (359.9, .3204)]), ("", INK, [(360, .2920), (361.25, .2763), (362.5, .2606)]), ("jump", BAD, [(359.9, .3204), (360, .2920)])],
           [(355, "355°"), (357.5, "357.5°"), (360, "0°"), (362.5, "2.5°")], marks=[(360, "prime meridian")]),
      [r"H18: 355\.0: 0\.2719 357\.5: 0\.2966 358\.75: 0\.3090 359\.9: 0\.3204 0\.0: 0\.2920 1\.25: 0\.2763 2\.5: 0\.2606", r"359\.9: 0\.2396 0\.0: 0\.2642"],
      (P + "models/earth/troposphere/ViennaModelCoefficientsLoader.java", 361, 364, range(361, 365)))

slide("F54", "wrong", "Atmosphere", "Kp for DTM2000 is not the delayed one",
      "The Kp values for DTM2000 are not those its interface describes",
      ["`DTM2000InputParameters` asks for the 3-hour index with a delay of 3 to 6 hours, and for the mean of the last 24 hours.",
       "`CssiSpaceWeatherData` returns the index of the current 3 hours and the mean of the current calendar day, including the hours still to come."],
      "Air density by DTM2000 when geomagnetic activity changes quickly.",
      line("Kp in the storm of 2003-10-29",
           [("24-hour value", BAD, [(-1, 3.7625, 0), (-0.01, 3.7625), (0, 7.3125), (6.01, 7.3125), (9.01, 7.3125), (12.01, 7.3125), (13, 7.3125, 0)]),
            ("3-hour value", INK, [(-1, 4.0, 0), (-0.01, 4.0), (0, 4.7), (3, 4.7, 0), (3, 4.0, 0), (5.99, 4.0), (6.01, 9.0), (9, 9.0, 0), (9.01, 8.0), (12, 8.0, 0), (12.01, 7.7), (13, 7.7, 0)])],
           [(0, "0h"), (3, "3h"), (6, "6h"), (9, "9h"), (12, "12h")], marks=[(6, "storm begins")], zero=True),
      [r"10-28T23:59:24\.000: 3 hours 4\.0, 24 hours 3\.7625", r"10-29T00:00:00\.000: 3 hours 4\.7, 24 hours 7\.3125", r"T05:59:24\.000: 3 hours 4\.0", r"T06:00:36\.000: 3 hours 9\.0", r"T09:00:36\.000: 3 hours 8\.0", r"T12:00:36\.000: 3 hours 7\.7"],
      (P + "models/earth/atmosphere/data/CssiSpaceWeatherData.java", 263, 270, [267, 268, 269]))

slide("F11", "wrong", "Atmosphere", "Monthly space weather held constant",
      "Monthly space weather predictions are held constant instead of interpolated",
      ["After the last daily prediction only monthly values exist, and `CssiSpaceWeatherData` interpolates between them.",
       "The loader sets that date at the line `BEGIN MONTHLY_FIT`, which comes after the monthly predictions. It becomes 2096-10-01, the last date of the file, and not 2027-01-15."],
      "Dates in the long-term predictions, with `SpaceWeather-All-v1.2.txt`.",
      line("81-day mean of F10.7, middle of 2030", [("F10.7", BAD, [(1, 70.1), (15, 70.1), (30, 70.1), (31, 70.1, 0), (31, 69.5)])],
           [(1, "1 June"), (15, "15 June"), (31, "1 July")]),
      [r"last daily predicted date 2096-10-01", r"2030-06-1: 70\.1", r"2030-06-15: 70\.1", r"2030-06-30: 70\.1", r"2030-07-1: 69\.5"],
      (P + "models/earth/atmosphere/data/CssiSpaceWeatherDataLoader.java", 115, 117, [115, 116]))

slide("F49", "wrong", "Atmosphere", "Modified Hopfield ignores water vapour",
      "ModifiedHopfieldModel does not use the water vapour pressure",
      ["The wet zenith delay is the same for dry and for humid air at 288.15 K. The wet refractivity `nw` is computed from the temperature alone."],
      "Every wet delay from this model.",
      bars("Wet zenith delay at 288.15 K (mm)", ("0 Pa of vapour", 9.752, BAD, "9.75"), ("1,000 Pa", 9.752, BAD, "9.75"), ("3,000 Pa", 9.752, BAD, "9.75")),
      [r"pressure of 0\.0 Pa: 0\.0097523", r"pressure of 1000\.0 Pa: 0\.0097523", r"pressure of 3000\.0 Pa: 0\.0097523"],
      (P + "models/earth/troposphere/ModifiedHopfieldModel.java", 100, 106, [106]))

slide("F34", "wrong", "Satellite navigation", "GLONASS sidereal time loses the precession",
      "GLONASSDate.getGMST() loses the precession since 2000",
      ["`computeGMST` divides a number of days by `Constants.JULIAN_CENTURY`, which is in seconds. The terms that depend on the time since 2000 almost vanish.",
       "`GLONASSDateTest` allows a difference of 3·10⁻³ rad, 0.17°."],
      "`GLONASSNumericalPropagator` turns by this angle and back, so positions only change through the direction of the Moon and the Sun.",
      line("GMST minus that of the IERS 2010 conventions (degrees)", [("getGMST()", BAD, [(2000, 0.0), (2012, -0.1537), (2024, -0.3075)])], [(2000, "2000"), (2012, "2012"), (2024, "2024")]),
      [r"2000-01-01.*: 0\.0000", r"2012-01-01.*: -0\.1537", r"2024-01-01.*: -0\.3075"],
      (P + "time/GLONASSDate.java", 181, 182, [182]))

slide("F36", "wrong", "Satellite navigation", "GLONASS time of day: Moscow or UTC",
      "GLONASS messages from RINEX files carry another time of day than the propagator assumes",
      ["`GLONASSNumericalPropagator` subtracts 3 hours from `getTime()`, so it expects the time of day in Moscow. For RINEX 2 files it stays 0, and for later versions it is in UTC.",
       "Shown with the accelerations of `brdc0130.22g` set to zero."],
      "Messages without accelerations. The Moon and the Sun are then put in the wrong direction.",
      bars("Median distance to the next message, 30 minutes later (m)", ("time as read", 6.4, BAD, "6.4"), ("time of day in Moscow", 1.6, OK, "1.6")),
      [r"messages without accelerations, propagated.*6\.4 m", r"time of day in Moscow as time.*1\.6 m"],
      (P + "propagation/numerical/GLONASSNumericalPropagator.java", 265, 265, [265]))

slide("F71", "wrong", "Satellite navigation", "Melbourne-Wübbena mixes signal pairs",
      "Combinations of two frequencies include pairs that do not belong together",
      ["With phases and ranges on L1, L2 and L5, the Melbourne-Wübbena combination is given for six sets of signals. Three of them mix different pairs.",
       "Without ambiguities it should be 0, also with ionospheric delay. With ranges on four signals, wide lanes are given for C5X, C7X and again for C7X, C5X."],
      "Observations with three or more frequencies.",
      bars("Melbourne-Wübbena combination without ambiguities, 10 m of ionospheric delay on G01 (m)",
           ("L1, L2 with C1, C2", 0.00, OK, "0.00"), ("L1, L5 with C1, C5", 0.00, OK, "0.00"), ("L2, L5 with C2, C5", 0.00, OK, "0.00"),
           ("L1, L2 with C1, C5", -0.56, BAD, "−0.56"), ("L2, L5 with C1, C2", 4.35, BAD, "4.35"), ("L2, L5 with C1, C5", 3.79, BAD, "3.79")),
      [r"L1X, L2X, C1X, C2X: 0\.00 m", r"L1X, L2X, C1X, C5X: -0\.56 m", r"L1X, L5X, C1X, C5X: 0\.00 m", r"L2X, L5X, C1X, C2X: 4\.35 m", r"L2X, L5X, C1X, C5X: 3\.79 m", r"L2X, L5X, C2X, C5X: -0\.00 m", r"C5X, C7X, -30\.69", r"C7X, C5X, 30\.69"],
      (P + "estimation/measurements/gnss/MelbourneWubbenaCombination.java", 153, 155, [155]))

slide("F66", "wrong", "Satellite navigation", "Antenna given for dates when not in use",
      "A satellite antenna is also given for dates when it was not in use",
      ["An ANTEX file lists the antennas of a satellite number with the dates between which they are valid. `AntexLoader` puts them in a `TimeSpanMap` by their start only.",
       "`igs20-small.atx` has two antennas for C19, one until June 2018 and one until November 2018. Both are also given for other years."],
      "Dates before the first antenna of a satellite, after the last one or between two.",
      table("Antenna of C19 in igs20-small.atx", ["Date", "Returned", "Valid"],
            [("2016-01-01", INK), ("C201", BAD), ("from November 2017", INK)], [("2018-01-01", INK), ("C201", OK), ("yes", INK)], [("2018-08-01", INK), ("C102", OK), ("yes", INK)], [("2030-01-01", INK), ("C102", BAD), ("until November 2018", INK)]),
      [r"on 2016-01-01: C201, valid from 2017-11-04T23:59:42", r"on 2018-01-01: C201", r"on 2018-08-01: C102", r"on 2030-01-01: C102, valid from 2018-06-14T08:46:42\.000Z until 2018-11-10"],
      (P + "gnss/antenna/AntexLoader.java", 134, 139, [136, 139]))

slide("F68", "wrong", "Satellite navigation", "Second earthquake drops the first deformation",
      "After a second earthquake, the deformation from the first one is dropped",
      ["`ITRF2020-psd-gnss.snx` has post-seismic corrections of TSKB for earthquakes in 2008 and 2011. After the second one, `getPsdTimeSpanMap()` only has those of the second.",
       "TSK2, SOLO, SIN1 and P101 in the same file also have two earthquakes."],
      "Stations with corrections for more than one earthquake.",
      bars("Post-seismic displacement of TSKB around the earthquake of 2011-03-11 (mm)", ("1 s before", 15.74, INK, "15.74"), ("1 s after", 0.00, BAD, "0.00")),
      [r"TSKB -1 s after the earthquake of 2011-03-11.*: 1, together 15\.74 mm", r"TSKB  1 s after the earthquake of 2011-03-11.*: 4, together 0\.00 mm"],
      (P + "files/sinex/Station.java", 244, 251, [249, 250]))

slide("F69", "wrong", "Satellite navigation", "SINEX station entries at wrong dates, or lost",
      "Entries of a SINEX station are given at dates they are not for, or lost",
      ["With eccentricities for 1988 to 1991 and for 1995, those of 1995 are also given in 1993.",
       "Of several solutions for a station, only the last is kept. Station 7839 has three positions in `SLRF2008_150928_2015.09.28.snx`, for 1983 to 1995, 1995 to 1999 and since 1999. `getPosition()` returns the third at all dates."],
      "Stations with gaps between entries or with more than one solution.",
      table("Eccentricity returned", ["Date", "Up (m)", "In the file"], [("1990-01-01", INK), ("0", OK), ("0", INK)], [("1993-01-01", INK), ("1", BAD), ("none", INK)], [("1995-06-01", INK), ("1", OK), ("1", INK)]),
      [r"on 1990-01-01: \{0; 0; 0\}", r"on 1993-01-01: \{1; 0; 0\}", r"on 1995-06-01: \{1; 0; 0\}"],
      (P + "files/sinex/Station.java", 219, 221, [220]))

slide("F67", "wrong", "Files", "SINEX dates one second early after a leap second",
      "SINEX dates are one second early after a leap second in the middle of a year",
      ["The date is computed as 1 January plus a number of days of 86,400 s. After a leap second in the same year, one second is missing."],
      "SINEX files with dates in the second half of a year with a leap second at the end of June, such as 2015.",
      pair("Date 15:200:00000, UTC", ("day 200 of 2015", "2015-07-19 00:00:00", OK, ""), ("as read", "2015-07-18 23:59:59", BAD, "")),
      [r"15:100:00000: 2015-04-10T00:00:00\.000 UTC", r"15:200:00000: 2015-07-18T23:59:59\.000 UTC"],
      (P + "files/sinex/ParseInfo.java", 344, 349, [348]))

slide("F61", "wrong", "Files", "RINEX 3 scale factor lost on a second line",
      "A scale factor in RINEX 3 is ignored when its list of types needs a second line",
      ["`SYS / SCALE FACTOR` says that the observations in the file are 100 times too large, for all 14 types. The 14 types take two lines, and the values are then returned as they are in the file."],
      "Observation files with a scale factor for more than 12 types.",
      pair("Observation of 100 with a scale factor of 100", ("scaled", "1", OK, ""), ("returned, for all 14 types", "100", BAD, "")),
      [r"14 observations of 100, all with a scale factor of 100: G01: C1C 100\.0 .*L5Q 100\.0"],
      (P + "files/rinex/observation/RinexObservationParser.java", 653, 660, [653, 658]))

slide("F62", "wrong", "Files", "RINEX 2 scale factor for all types ignored",
      "A scale factor in RINEX 2 for all types is ignored",
      ["In `OBS SCALE FACTOR`, 0 types stands for all of them. Orekit then makes an empty list, and no observation is scaled. With the type named, it works."],
      "Version 2 observation files with one scale factor for all types.",
      pair("Observation of 100 with a scale factor of 10", ("for 1 type, C1", "10", OK, ""), ("for 0 types, all of them", "100", BAD, "")),
      [r"0     1    C1\": G01: C1 10\.0", r"10     0\": G01: C1 100\.0"],
      (P + "files/rinex/observation/RinexObservationParser.java", 481, 486, [484]))

slide("F63", "wrong", "Files", "Hatanaka: old flags for a returning satellite",
      "In Hatanaka files, a satellite that comes back gets the flags it had before",
      ["G01 has loss of lock 1 and signal strength 7, is missing at the next epoch, and then starts again with no flags in the file. It is returned with 1 and 7 again."],
      "Compressed observation files where satellites disappear and come back.",
      table("G01 in a compressed file", ["Epoch", "Loss of lock", "Signal strength"], [("first", INK), ("1", OK), ("7", OK)], [("second", INK), ("missing", INK), ("missing", INK)], [("third, no flags in the file", INK), ("1", BAD), ("7", BAD)]),
      [r"23:59:42\.000Z, G01: loss of lock 1, signal strength 7", r"00:01:42\.000Z, G01: loss of lock 1, signal strength 7"])

slide("F26", "wrong", "Files", "OEM INTERPOLATION method has no effect",
      "The INTERPOLATION method of an OEM has no effect on its propagator",
      ["`HERMITE`, `LAGRANGE` and `LINEAR` give the same position between two states: that of a Hermite interpolation, which also uses the velocities."],
      "Orbit ephemeris messages that ask for another method than Hermite.",
      table("Position between two states, degree 1 (m)", ["INTERPOLATION", "x", "y"],
            [("HERMITE", INK), ("6,971,668.896", OK), ("629,149.823", OK)], [("LAGRANGE", INK), ("6,971,668.896", BAD), ("629,149.823", BAD)], [("LINEAR", INK), ("6,971,668.896", BAD), ("629,149.823", BAD)]),
      [r"HERMITE.*\{6,971,668\.896\d*; 629,149\.822", r"LAGRANGE.*\{6,971,668\.896", r"LINEAR.*\{6,971,668\.896"],
      (P + "files/general/EphemerisSegmentPropagator.java", 81, 84, [82]))

slide("F28", "wrong", "Files", "CPF: velocities unused, unknown lines skipped",
      "In CPF files, velocities are not used and unknown lines are skipped",
      ["Velocity records (`20`) are stored with the points, but the propagator differentiates the positions instead.",
       "With `1O` typed for `10` in one position record, the file is read with one position fewer and no message. An empty comment, a line with `00` alone, throws an `ArrayIndexOutOfBoundsException`."],
      "Laser-ranging predictions with velocity records, or with damaged lines.",
      table("Velocity at the date of a record (m/s)", ["", "x", "y", "z"],
            [("in the file", INK), ("1,000", OK), ("2,000", OK), ("3,000", OK)], [("returned", INK), ("−629.06", BAD), ("6,970.62", BAD), ("0", BAD)]),
      [r"CPF: 4 positions; second velocity in the file \{1,000; 2,000; 3,000\}, interpolated at the same date \{-629\.05\d+; 6,970\.62\d+; 0\}", r"with 1O for 10.*: 3 positions", r"empty comment: java\.lang\.ArrayIndexOutOfBounds"])

slide("F78", "wrong", "Files", "AEM ANGVEL_FRAME has no effect",
      "The ANGVEL_FRAME of an AEM has no effect on the angular velocities",
      ["An attitude ephemeris message gives the angular velocity (0, 0, 1) °/s for a spacecraft turned by 90° around X. `ANGVEL_FRAME` says in which frame."],
      "Attitude ephemeris messages of version 2 with angular velocities.",
      table("Spin along the spacecraft axes (°/s)", ["ANGVEL_FRAME", "Orekit", "Expected"], [("SC_BODY_1", INK), ("(0, 1, 0)", BAD), ("(0, 0, 1)", OK)], [("EME2000", INK), ("(0, 1, 0)", INK), ("(0, 1, 0)", OK)]),
      [r"velocity \(0, 0, 1\) deg/s in the spacecraft frame: \(0\.000, 1\.000, 0\.000\)", r"the same numbers in the outer frame: \(0\.000, 1\.000, 0\.000\)"],
      (P + "files/ccsds/ndm/adm/aem/AemMetadata.java", 204, 206, [205]))

slide("F79", "wrong", "Files", "AEM attitude inverted twice",
      "Attitudes given from the spacecraft to the outer frame are inverted once too often",
      ["The same numbers are read once as an attitude from EME2000 to the spacecraft, and once the other way around. The two attitudes must be opposite.",
       "`getAngularCoordinates()` gets this right. The attitude provider of the same segment gives the same attitude for both."],
      "Attitude messages with `REF_FRAME_A = SC_BODY_1`.",
      table("Y axis of the outer frame, along the spacecraft axes", ["Attitude from", "Coordinates", "Provider"], [("EME2000 to spacecraft", INK), ("(0, 0, −1)", OK), ("(0, 0, −1)", OK)], [("spacecraft to EME2000", INK), ("(0, 0, 1)", OK), ("(0, 0, −1)", BAD)]),
      [r"AEM from EME2000 to the spacecraft: .*\{0; 0; -1\} from the coordinates, \{0; -0; -1\} from the provider", r"from the spacecraft to EME2000: .*\{0; 0; 1\} from the coordinates, \{0; -0; -1\} from the provider"],
      (P + "files/ccsds/ndm/adm/AttitudeEndpoints.java", 263, 265, [265]))

slide("F80", "wrong", "Files", "APM angular velocity frame ignored",
      "An APM is read with its angular velocity frame ignored, and without an epoch",
      ["An attitude parameter message gives the angular velocity (0, 0, 1) °/s for a spacecraft turned by 90°. In the outer frame, these numbers mean another spin than in the spacecraft frame.",
       "Without the mandatory `EPOCH`, the message is accepted and its epoch is null."],
      "Attitude parameter messages with angular velocities.",
      table("Spin along the spacecraft axes (°/s)", ["ANGVEL_FRAME", "Orekit"], [("SC_BODY_1", INK), ("(0, 0, 1)", OK)], [("EME2000", INK), ("(0, 0, 1)", BAD)]),
      [r"APM with the angular velocity \(0, 0, 1\) deg/s in the spacecraft frame: \(0\.000, 0\.000, 1\.000\)", r"the same numbers in the outer frame: \(0\.000, 0\.000, 1\.000\)", r"APM without EPOCH: read, epoch null"],
      (P + "files/ccsds/ndm/adm/apm/ApmData.java", 259, 262, [261]))

slide("F84", "wrong", "Files", "OCM GM not used for its elements",
      "The GM of an OCM is not used to convert its orbital elements",
      ["An orbit comprehensive message has Keplerian elements and gives GM = 300,000 km³/s² with them. The velocity is the same with and without this line."],
      "Messages with orbital elements and a `GM` that differs from the one given to the parser.",
      pair("Speed from the elements", ("no GM in the message", "7,546.8 m/s", OK, "computed with 398,600.4 km³/s²"), ("GM = 300,000 km³/s² in the message", "7,546.8 m/s", BAD, "computed with 398,600.4 km³/s²")),
      [r"OCM with Keplerian elements, velocity: 7546\.80\d+ m/s, computed with 3\.986004415E14", r"GM = 300000 km3/s2 in the message: 7546\.80\d+ m/s, computed with 3\.986004415E14 .*GM = Optional\[3\.0E14\]"],
      (P + "files/ccsds/ndm/odm/ocm/TrajectoryStateHistory.java", 128, 130, [129]))

slide("F85", "wrong", "Files", "CCSDS messages changed when written again",
      "CCSDS messages are changed or refused when they are written again",
      ["Messages were read and written again. A true anomaly comes back as a mean anomaly with the same number, which is another place on the orbit."],
      "Programs that read, change and write CCSDS messages.",
      table("Read and written again", ["Read", "Written"], [("OMM: TRUE_ANOMALY", INK), ("MEAN_ANOMALY, same number", BAD)], [("OMM: BTERM and AGOM", INK), ("refused, asks for BSTAR", BAD)], [("OPM: accelerations", INK), ("left out", BAD)],
            [("OPM: manoeuvre without MAN_DURATION", INK), ("refused", BAD)], [("CDM 2.0: classification, conjunction ID, …", INK), ("left out", BAD)]),
      [r"true anomaly, written again: \[MEAN_ANOMALY = 150\.1602\]", r"the same, written again: .*missing mandatory key BSTAR", r"X_DDOT = 0\.001 km/s2, written again: \[\]", r"without MAN_DURATION, written again: .*missing mandatory key MAN_DURATION", r"CDM 2\.0, lines read: true", r"the same lines written again: \[\]"],
      (P + "files/ccsds/ndm/odm/omm/MeanKeplerianElementsWriter.java", 78, 78, [78]))

# ---------------------------------------------------------------- damaged or missing data

slide("F32", "input", "Satellite navigation", "Truncated navigation file: invented values",
      "A navigation file that ends within a message gives a message with invented values",
      ["`Example_GPS_Rinex304.n` was cut inside its first message. The parser returns a message without an error, and fills in what is missing with the defaults of the factory."],
      "Files cut off by an interrupted download or a full disk.",
      table("First message, by the last line kept", ["", "a (km)", "e", "i (rad)"],
            [("whole", INK), ("26,560.5", OK), ("0.010476", OK), ("0.98330", OK)], [("line 11", INK), ("26,560.5", OK), ("0.010476", OK), ("0.97738", BAD)], [("line 9", INK), ("26,000.0", BAD), ("0.00000001", BAD), ("0.97738", BAD)]),
      [r"one whole message: a = 2\.65605\d+E7, e = 0\.010475\d+, i = 0\.98330", r"after line 11.*a = 2\.65605\d+E7.*i = 0\.97738", r"after line 9.*a = 2\.6E7, e = 1\.0E-8, i = 0\.97738"],
      (P + "propagation/analytical/gnss/data/GNSSOrbitalElementsFactory.java", 513, 521, [515, 519]))

slide("F59", "input", "Files", "Cut observation file read without a message",
      "Observation files that are cut are read without a message",
      ["A RINEX observation file with two epochs of two satellites, cut at different lines. If it ends within its header, there are no observations. If it ends within an epoch, that epoch has one satellite."],
      "Files cut off by an interrupted download or a full disk.",
      bars("Observations read from a file with 4", ("whole", 4, OK, "4"), ("cut within an epoch", 3, BAD, "3"), ("cut within the header", 0, BAD, "0")),
      [r"4 observations, whole: 4 read", r"END OF HEADER: 0 read", r"MARKER TYPE: 0 read", r"with G02: 3 read"])

slide("F56", "input", "Gravity and tides", "BLQ line with a missing column: 7 m tide",
      "Ocean loading files with a missing column are read with invented values",
      ["If a line has 10 numbers instead of 11, the last one is split in two: `.00037` becomes `.0003` and `7`. The tides after the gap get the values of their neighbours.",
       "No error is raised."],
      "Damaged BLQ files.",
      table("Amplitudes read (m)", ["Tide", "11 numbers", "one missing"],
            [("Q₁", INK), ("0.00003", OK), ("0.00082", BAD)], [("Mf", INK), ("0.00082", OK), ("0.00044", BAD)], [("Mm", INK), ("0.00044", OK), ("0.00030", BAD)], [("Ssa", INK), ("0.00037", OK), ("7.0", BAD)]),
      [r"Q1 3\.0E-5, Mf 8\.2E-4, Mm 4\.4E-4, Ssa 3\.7E-4", r"Q1 8\.2E-4, Mf 4\.4E-4, Mm 3\.0E-4, Ssa 7\.0"],
      (P + "models/earth/displacement/OceanLoadingCoefficientsBlqParser.java", 56, 60, [57, 60]))

slide("F52", "input", "Atmosphere", "IONEX 9999 “no value” used as data",
      "In IONEX maps, the “no value” marker 9999 is used as a measurement",
      ["The files say “9999, if no value available”. Here 9999 was put in place of the values around the North Pole in `gpsg0150.19i`, and `GlobalIonosphereMapModel` used it as a content of electrons."],
      "Maps that leave places without a value.",
      pair("Vertical delay of L1 near the pole", ("with the values", "1.5 m", OK, ""), ("with 9999, no value", "162 m", BAD, "")),
      [r"IONEX maps: 1\.4938", r"no value available, there: 162\.35"],
      (P + "models/earth/ionosphere/GlobalIonosphereMapModel.java", 684, 690, [689]))

slide("F24", "input", "Files", "Damaged OEM read with data missing",
      "Damaged OEM files are read without a message, with part of the data missing",
      ["An orbit ephemeris message with two segments, damaged in three ways. Two of them go unnoticed; the third ends in an exception that does not name the file or the line."],
      "Files that are incomplete.",
      table("Reading a damaged OEM", ["Damage", "Result"],
            [("no states in the first segment", INK), ("one segment, no message", BAD)], [("cut off within a covariance", INK), ("states without covariance, no message", BAD)], [("cut off after META_STOP", INK), ("NullPointerException", BAD)]),
      [r"OEM with 2 segments: \[4 states.*\] \[4 states", r"without the states of the first: \[4 states[^]]*\]$", r"cut off within the covariance: .*0 covariances", r"cut off before the states: java\.lang\.NullPointerException"])

slide("F25", "input", "Files", "OEM in XML: mandatory elements may be missing",
      "OEM state vectors in XML may lack mandatory elements",
      ["The XML form of an orbit ephemeris message is read without an error when an element of a state vector is missing."],
      "Orbit ephemeris messages in XML.",
      table("First state as read", ["Element left out", "Result"], [("none", INK), ("x = 7,000,000 m", OK)], [("X", INK), ("x = NaN", BAD)], [("EPOCH", INK), ("date = null", BAD)]),
      [r"OEM in XML: .*x = 7000000\.0", r"without the first X: .*x = NaN", r"without the first EPOCH: .*first at null"])

slide("F81", "input", "Files", "CDM without MISS_DISTANCE: 0 m",
      "A conjunction message without MISS_DISTANCE is read as a miss distance of 0 m",
      ["The key is mandatory in a conjunction data message. Without it, no error is raised, and the two objects seem to collide."],
      "Incomplete conjunction data messages.",
      pair("Miss distance as read", ("in the message", "715 m", OK, ""), ("line left out", "0 m", BAD, "no error")),
      [r"CDM, miss distance: 715\.0 m", r"CDM without MISS_DISTANCE: 0\.0 m"],
      (P + "files/ccsds/ndm/cdm/CdmRelativeMetadata.java", 192, 193, [193]))

slide("F83", "input", "Files", "Incomplete CCSDS messages lose data silently",
      "Incomplete CCSDS messages are read without an error, with data missing or repeated",
      ["One line was left out of a message, or written twice. The segment or manoeuvre it belongs to is lost, and nothing says so."],
      "Messages that are cut off or damaged.",
      table("Reading a damaged message", ["Damage", "Complete", "Read"], [("OPM: last line of manoeuvre 2 missing", INK), ("2 manoeuvres", OK), ("1", BAD)], [("TDM: no DATA_STOP", INK), ("2 observations", OK), ("none", BAD)],
            [("TDM: a second DATA_START", INK), ("2 observations", OK), ("1", BAD)], [("AEM: no DATA_STOP", INK), ("1 segment", OK), ("none", BAD)], [("OCM: TRAJ_STOP twice", INK), ("1 trajectory", OK), ("2", BAD)], [("OCM: no TRAJ_STOP", INK), ("1 trajectory", OK), ("none", BAD)]),
      [r"OPM with 2 manoeuvres: 2", r"without the last line of the second: 1 ", r"observations in each segment: \[2\]", r"TDM without DATA_STOP: \[\]", r"before the second observation: \[1\]", r"AEM without DATA_STOP, segments: 0", r"TRAJ_STOP twice: 2 trajectories", r"OCM without TRAJ_STOP: \[\]"],
      (P + "files/ccsds/ndm/odm/opm/OpmParser.java", 505, 509, [505]))

slide("F82", "input", "Files", "CDM user parameters lost or refused",
      "User-defined parameters of a CDM can be lost or refused",
      ["They count for the whole message. If both objects of an XML message have a parameter of the same name, only the second value is left, without an error.",
       "Two forms are refused: `<USER_DEFINED parameter=\"OWNER\">`, which other messages accept, and parameters in text after a second object without an alternate covariance."],
      "Conjunction data messages with user-defined parameters.",
      table("Parameter OWNER as read", ["Object", "In the message", "Read"], [("1", INK), ("FIRST", OK), ("SECOND", BAD)], [("2", INK), ("SECOND", OK), ("SECOND", OK)]),
      [r"parameters of both: \[\{OWNER=SECOND\}, \{OWNER=SECOND\}\]", r"USER_DEFINED with an attribute: .*unexpected keyword", r"the same without the alternate covariance: .*OrekitException"],
      (P + "files/ccsds/ndm/cdm/CdmParser.java", 279, 281, [280]))

slide("F12", "input", "Gravity and tides", "Gap in an ocean tide file becomes NaN",
      "A coefficient missing from an ocean tide file silently becomes NaN",
      ["For a wave whose lines are only (2,0) and (3,1), `OceanTidesReader` leaves NaN at (3,0). `OceanTidesWave` then uses every term up to the largest degree and order found."],
      "Files with gaps. The FES2004 file of orekit-data has none.",
      pair("Part of the wave in C₃₀", ("a line of zeros for (3,0)", "0.0", OK, ""), ("no line for (3,0)", "NaN", BAD, "")),
      [r"its part of C30 is NaN; with a line of zeros for \(3,0\) it is 0\.0"],
      (P + "forces/gravity/potential/OceanTidesReader.java", 158, 163, [161]))

# ---------------------------------------------------------------- NaN, exceptions and failures

slide("F45", "fail", "Propagation", "Backward burn starts without thrust",
      "A burn propagated backward has no thrust at the first evaluation, and the propagation can fail",
      ["Going backward, `ConstantThrustManeuver` gives no acceleration at the initial date and 0.8 m/s² one millisecond away. Forward it gives 0.8 at both.",
       "The change is recorded as valid strictly before the date, but the integrator restarts at the date itself. With a smallest step of 0.1 s it stops: “minimal step size (1.00E-01) reached, integration needs 7.09E-02”."],
      "Backward propagation that starts in, enters or leaves a burn.",
      bars("Evaluations for a propagation through a burn", ("forward", 409, OK, "409"), ("backward, mirrored in time", 1189, BAD, "1,189")),
      [r"forward through a burn, smallest step 1\.0E-6 s: 409", r"backward through a burn, smallest step 1\.0E-6 s: 1189", r"minimal step size \(1\.00E-01\) reached, integration needs 7\.09E-02", r"backward, started in the middle of a burn: acceleration at the start 0\.0 m/s2, 1 ms later 0\.8"],
      (P + "forces/maneuvers/trigger/IntervalEventTrigger.java", 181, 185, [184]))

slide("F18", "fail", "Orbits", "Decaying TLE: NaN, then an internal error",
      "A decaying TLE can give NaN positions without an error, and event detection then fails",
      ["Satellite 22312 of Orekit’s own test file `SatCode-entry`. The position passes close to the Earth’s centre and then becomes NaN, without an exception.",
       "With a `NodeDetector`, the outcome depends on the end date. The error says nothing about the TLE."],
      "Two-line elements propagated beyond the decay of the satellite.",
      table("TLEPropagator after the element epoch", ["", "Result"],
            [("19 days", INK), ("64 km from the Earth’s centre", BAD)], [("20 days", INK), ("position NaN", BAD)], [("480 h with a NodeDetector", INK), ("position NaN", BAD)], [("481 h with a NodeDetector", INK), ("OrekitInternalError", BAD)]),
      [r"day 19: \{P\(-32684\.52\d+, -14378\.21\d+, -52829\.57", r"day 20: \{P\(NaN", r"480\.0 hours ends with position \{\(NaN\)", r"481\.0 hours ends with org\.orekit\.errors\.OrekitInternalError"])

slide("F50", "fail", "Atmosphere", "GPT2, GPT2w and GPT3 fail near the South Pole",
      "GPT2, GPT2w and GPT3 fail near the South Pole",
      ["The southernmost points of the 5° grids in Orekit’s tests are at −87.5°. South of them, `getWeatherParameters` throws an exception. Near the North Pole it returns a result."],
      "Stations south of the last row of the grid.",
      table("Pressure by GPT3", ["Latitude", "Result"],
            [("90°", INK), ("669.5 hPa", OK)], [("88°", INK), ("670.8 hPa", OK)], [("−87°", INK), ("669.5 hPa", OK)], [("−88°", INK), ("ArrayIndexOutOfBoundsException", BAD)], [("−90°", INK), ("ArrayIndexOutOfBoundsException", BAD)]),
      [r"latitude 90\.0: 66953\.", r"latitude 88\.0: 67082\.", r"latitude -87\.0: 66954\.", r"latitude -88\.0: java\.lang\.ArrayIndexOutOfBounds", r"latitude -90\.0: java\.lang\.ArrayIndexOutOfBounds"],
      (P + "models/earth/weather/Grid.java", 88, 91, [90]))

slide("F16", "fail", "Orbits", "Brouwer-Lyddane near 180° returns NaN",
      "Brouwer-Lyddane accepts mean orbits close to 180° of inclination and returns NaN",
      ["Mean elements with e = 0.1 at 179.9° and at 180° are accepted. All positions are then NaN, without an exception."],
      "Retrograde orbits close to the equator.",
      table("Position after 1,000 s, e = 0.1", ["Mean inclination", "x, y, z"], [("179.9°", INK), ("NaN, NaN, NaN", BAD)], [("180°", INK), ("NaN, NaN, NaN", BAD)]),
      [r"i = 179\.9 degrees: position after 1000 s = \{\(NaN\)", r"i = 180\.0 degrees: position after 1000 s = \{\(NaN\)"])

slide("F21", "fail", "Orbits", "Retrograde equatorial CircularOrbit: NaN",
      "A CircularOrbit given by its elements has a NaN position when it is retrograde and equatorial",
      ["The elements define the position, and `KeplerianOrbit` returns it. `CircularOrbit` computes it from `getHx` and `getHy`, which are NaN within 10⁻¹⁰ rad of i = π."],
      "Circular elements with an inclination of 180°.",
      table("Position for i = π (m)", ["", "x", "y"], [("KeplerianOrbit", INK), ("3,782,116.141", OK), ("−5,890,296.894", OK)], [("CircularOrbit", INK), ("NaN", BAD), ("NaN", BAD)]),
      [r"i = 3\.141592653589793: KeplerianOrbit at \{3,782,116\.141\d*; -5,890,296\.8936\d*; [^}]*\}, CircularOrbit at \{\(NaN\)"],
      (P + "orbits/CircularOrbit.java", 557, 563, [559, 560]))

slide("F10", "fail", "Gravity and tides", "ICGEM 2.0: NullPointerException outside all intervals",
      "Dates outside every interval of an ICGEM 2.0 file end in a NullPointerException",
      ["The coefficient was asked for five years after its last interval. The exception comes from inside `getRawCnm`, with nothing that points to the date or the file."],
      "Fields in the ICGEM 2.0 format, at dates they do not cover.",
      pair("C₂₀ five years after the last interval", ("returned", "NullPointerException", BAD, "“this.val$piece” is null")),
      [r"C20 five years after the last interval: java\.lang\.NullPointerException.*val\$piece"],
      (P + "forces/gravity/potential/PiecewiseSphericalHarmonics.java", 124, 130, [130]))

slide("F77", "fail", "Propagation", "Slope filter on NaN: propagation never ends",
      "A propagation does not end if a filtered detector is not a number at the start",
      ["A `FieldOfViewDetector` whose target has a larger radius than its distance is not a number. Alone, it finds no event and the propagation ends. In an `EventSlopeFilter`, the propagation never gets past its start."],
      "Slope filters on detectors that can be NaN.",
      pair("Propagation over 600 s", ("detector alone", "finished", OK, ""), ("in an EventSlopeFilter", "still running after 5 s", BAD, "")),
      [r"a detector that is not a number: finished", r"in an EventSlopeFilter: still running after 5 s"],
      (P + "propagation/events/EventState.java", 175, 179, [175]))

slide("F75", "fail", "Propagation", "Ground-pointing attitude fails far from the Earth",
      "Attitudes that point to the ground sometimes fail far from the Earth",
      ["On an orbit with a semi-major axis of 10⁹ m, `NadirPointing.getAttitude` throws an exception at some places: “0 is larger than the maximum (0)”. `getAttitudeRotation` works at all of them.",
       "A propagator computes the full attitude for every state it returns. One such place ends the propagation, even if nothing uses the attitude."],
      "Orbits far from the Earth with ground-pointing attitudes.",
      pair("Failures at 2,000 places on the orbit", ("getAttitudeRotation", "none", OK, ""), ("getAttitude", "10", BAD, "")),
      [r"getAttitude fails at 10 of 2000 places \(0 is larger than the maximum \(0\)\), getAttitudeRotation at none"])

slide("F64", "fail", "Files", "Hatanaka file with a blank line never finishes",
      "A Hatanaka file with a blank third line is never finished",
      ["`HatanakaCompressFilter` was still reading such a file after 5 s, adding characters to a `StringBuilder`."],
      "Damaged compressed observation files.",
      pair("Reading a file of a few lines", ("after 5 s", "still reading", BAD, "at java.lang.StringBuilder.append")),
      [r"still reading after 5 s, at java\.base/java\.lang\.StringBuilder\.append"])

slide("F60", "fail", "Files", "Observation files with empty epochs or events refused",
      "Observation files with an epoch without satellites or some event records cannot be read",
      ["The record between two epochs is valid in each case. The parser takes the line that follows it for something else, and gives up on the file."],
      "RINEX files with these records.",
      table("Record between two epochs", ["Version", "Record", "Exception"],
            [("2", INK), ("epoch without satellites", INK), ("unable to parse line", BAD)], [("2", INK), ("event without lines", INK), ("unable to parse line", BAD)],
            [("3", INK), ("event without lines", INK), ("unknown satellite system >", BAD)], [("3", INK), ("event with MARKER NAME", INK), ("unable to parse line", BAD)]),
      [r"version 2 file with 2 epochs and one without satellites in between: .*unable to parse line 17", r"version 2 file with 2 epochs and an event without lines in between: .*unable to parse line 18",
       r"version 3 .* event with 0 header lines in between: .*unknown satellite system >", r"version 3 .* event with 1 header lines in between: .*unable to parse line 17.*MARKER NAME"])

slide("F65", "fail", "Files", "RINEX 2 PRN / # OF OBS: NullPointerException",
      "A version 2 file of several systems with PRN / # OF OBS lines ends in a NullPointerException",
      ["The types of observations are looked up by the system of the satellite. The exception does not name the file or the line."],
      "Version 2 files of several systems that count the observations of each satellite.",
      pair("Reading the file", ("returned", "NullPointerException", BAD, "“types” is null")),
      [r"java\.lang\.NullPointerException.*\"types\" is null"],
      (P + "files/rinex/observation/RinexObservationParser.java", 801, 807, [801, 807]))

# ---------------------------------------------------------------- small or internal

slide("F55", "small", "Atmosphere", "JB2008: infinite density just above 105 km",
      "JB2008 gives an infinite density within 0.2 nm above 105 km",
      ["From 1.5·10⁻¹¹ to 1.7·10⁻¹⁰ m above 105 km, the density is infinite. Below and above that range it is normal."],
      "Calls with an altitude in this range of 0.16 nm.",
      pair("Density (kg/m³)", ("at 105 km", "2.18·10⁻⁷", OK, ""), ("up to 0.17 nm above", "∞", BAD, "")),
      [r"density at 105 km: 2\.1795\d+E-7; infinite from 1\.455\d+E-11 to 1\.746\d+E-10 m above"])

slide("F57", "small", "Gravity and tides", "BLQ site with a typing error left out",
      "A BLQ site whose coordinates cannot be read is left out without a message",
      ["The only site of the file has `11.92o4` for its longitude, with the letter o. The file is read without an error, and the list of sites is empty."],
      "Damaged ocean loading files.",
      pair("Sites", ("in the file", "1", OK, ""), ("read", "0", BAD, "")),
      [r"typing error in its longitude: 0"])

slide("F27", "small", "Files", "OEM writes NaN as “null”",
      "An OEM with a NaN coordinate is written with the text “null”",
      ["`OemParser` reads `NaN` as a coordinate, but cannot read the `null` that the writer puts in its place. The file cannot be read again."],
      "Writing states that contain NaN.",
      pair("The coordinate", ("in memory", "NaN", OK, ""), ("in the written file", "null", BAD, "“unable to parse line 18 of file x”")),
      [r"as written: .* null .*unable to parse line 18"])

slide("F29", "small", "Files", "STK: announced number of points not checked",
      "The number of points announced in an STK .e file is not checked",
      ["A file that announces 1,000 points and holds 3 is read without a message, so a file that was cut short goes unnoticed."],
      "STK ephemeris files that are incomplete.",
      pair("Ephemeris points", ("announced", "1,000", OK, ""), ("read, without a message", "3", BAD, "")),
      [r"announces 1000 points: 3 points read"],
      (P + "files/stk/STKEphemerisFileParser.java", 326, 329, [327, 328]))

slide("F37", "small", "Satellite navigation", "Group delay always 0 for Galileo and BeiDou",
      "ClockCorrectionsProvider gives a group delay of 0 for Galileo and BeiDou",
      ["These messages have two delays with their own getters. `getTgd()`, which the provider uses, stays 0 whatever the message says."],
      "Clock corrections for Galileo and BeiDou.",
      pair("Group delay of a Galileo message (s)", ("E5a/E1 in the message", "2.33·10⁻¹⁰", OK, ""), ("from the provider", "0", BAD, "")),
      [r"E5a/E1 of 2\.328\d+E-10 s: group delay from ClockCorrectionsProvider 0\.0"],
      (P + "propagation/analytical/gnss/ClockCorrectionsProvider.java", 113, 113, [113]))

slide("F58", "small", "Satellite navigation", "Seven GPS types on band 1 placed on G02",
      "Seven observation types on band 1 are taken as signals on G02 for GPS",
      ["In `PredefinedObservationType`, the range C1M is on G01, but the Doppler, phase and signal strength of the same signal are on G02. So are D1P, S1P, D1R and S1R."],
      "Observations of types D1M, L1M, S1M, D1P, S1P, D1R and S1R.",
      table("Signal for GPS", ["Type", "Returned", "Band 1"], [("C1M", INK), ("G01", OK), ("G01", INK)], [("D1M, L1M, S1M", INK), ("G02", BAD), ("G01", INK)], [("D1P, S1P", INK), ("G02", BAD), ("G01", INK)], [("D1R, S1R", INK), ("G02", BAD), ("G01", INK)]),
      [r"whose GPS signal is G02: D1M D1P D1R L1M S1M S1P S1R; C1M has G01"],
      (P + "gnss/PredefinedObservationType.java", 373, 373, [373]))

slide("F70", "small", "Files", "SINEX phase centers filed under vehicle number",
      "Phase centers from SINEX are filed under the number of the space vehicle",
      ["`ESA0OPSFIN_20241850000_01D_01D_SOL.SNX` says that vehicle G061 is PRN 02, and gives a phase center for G061. `getSatellitesPhaseCenters()` has it under G61 and has nothing for G02."],
      "Phase centers looked up by PRN.",
      pair("Phase center of G061, which is PRN 02", ("by PRN", "G02", OK, ""), ("in the map", "G61", BAD, "")),
      [r"G061 02 2004-045A", r"G061 1 0\.6819 0\.0013"],
      (P + "files/sinex/SingleLineBlockPredicate.java", 190, 190, [190]))

slide("F86", "small", "Files", "CCSDS: “UNKNOWN” refused, null pointers",
      "Smaller problems in the CCSDS messages",
      ["The third value of `YesNoUnknown` is misspelled. A conjunction data message that says `UNKNOWN` is refused, and one that says `UNKOWN` is read.",
       "`getRangeModulus` and `getCorrectionRange` of a TDM return an `Optional`, but throw a `NullPointerException` if there is no value. So does an XML element whose last child has its own name."],
      "Messages with these contents.",
      table("OBS_BEFORE_NEXT_MESSAGE in a CDM", ["Value", "Result"], [("YES", INK), ("read", OK)], [("UNKNOWN", INK), ("refused", BAD)], [("UNKOWN", INK), ("read", BAD)]),
      [r"= YES: Optional\[YES\]", r"= UNKNOWN: .*unable to parse", r"= UNKOWN: Optional\[UNKOWN\]", r"getRangeModulus: java\.lang\.NullPointerException", r"getCorrectionRange: java\.lang\.NullPointerException", r"child has the same name: java\.lang\.NullPointerException"],
      (P + "files/ccsds/definitions/YesNoUnknown.java", 29, 30, [30]))

slide("F38", "small", "Files", "Short RINEX header line: raw exception",
      "A RINEX header line shorter than 60 characters ends in a StringIndexOutOfBoundsException",
      ["Damaged files normally give an `OrekitException` with the line and the file. Here the exception comes from `String` and names neither."],
      "Damaged RINEX headers.",
      pair("Header line of 6 characters", ("returned", "StringIndexOutOf­BoundsException", BAD, "Range [60, 6) out of bounds for length 6")),
      [r"header line of 6 characters: java\.lang\.StringIndexOutOfBoundsException: Range \[60, 6\) out of bounds for length 6"])

slide("F13", "small", "Gravity and tides", "Tides with order above degree: “no data”",
      "Asking for ocean tides with an order above the degree says there are no data",
      ["`getOceanTidesWaves(4, 5)` fails although the file goes to 100×100. The largest order found is 4, which never equals the 5 asked for."],
      "Requests with an order above the degree.",
      pair("getOceanTidesWaves(4, 5)", ("in the folder", "data up to 100×100", OK, "fes2004_Cnm-Snm.dat"), ("exception", "“no ocean tide data loaded”", BAD, "")),
      [r"getOceanTidesWaves\(4, 5\) with fes2004_Cnm-Snm\.dat \(up to 100x100\) present: no ocean tide data loaded"],
      (P + "forces/gravity/potential/OceanTidesReader.java", 184, 186, [184]))

slide("F14", "small", "Gravity and tides", "Pole tides use the mean pole of 2010",
      "The pole tides use the mean pole of the 2010 edition of the conventions",
      ["That mean pole is a line extrapolated since 2010. The IERS web pages say that updated chapters 6 and 7 replace it by a secular pole."],
      "Solid and ocean pole tides.",
      line("x of the mean pole used for the pole tide (mas)", [("mean pole", INK, [(2005, 70.6), (2015, 137.7), (2024, 206.2)])], [(2005, "2005"), (2015, "2015"), (2024, "2024")], marks=[(2010, "extrapolated from here")], zero=True),
      [r"2005: .*x = 70\.6", r"2015: .*x = 137\.7", r"2024: .*x = 206\.2, y = 343\.8"],
      note="The same pages call these updates working versions, not an approved edition. The size of the difference was not determined. Sources: iers-conventions.obspm.fr/chapter7.php and conventions_versions.php")

slide("F17", "small", "Orbits", "Mean elements: one iteration too many reported",
      "FixedPointConverter reports one iteration too many when it fails",
      ["The converter from osculating to mean elements stops after its limit of 200 iterations. The message says 201."],
      "The text of the exception.",
      pair("Iterations", ("limit", "200", OK, ""), ("in the message", "201", BAD, "“… mean parameters after 201 iterations”")),
      [r"200 iterations allowed: .* after 201 iterations"])

slide("F19", "small", "Propagation", "Events depend on earlier use of the propagator",
      "Events found on an analytical propagator can depend on its earlier use",
      ["Six elevation detectors on a low orbit, 20 days backward. A propagator that first went forward finds one pass fewer, because `EventState.init` does not clear `earliestTimeConsidered`.",
       "The missing pass lasts 289 s, less than the check interval of 600 s. It is only found through events of the other detectors."],
      "Passes shorter than the check interval, when detectors are used again.",
      table("Rises and sets, 20 days backward", ["Propagator", "Events"], [("new", INK), ("468", OK)], [("first went forward", INK), ("466", BAD)], [("first went forward, new detectors", INK), ("468", OK)]),
      [r"468 with a new propagator", r"466 with one that first went forward", r"468 with one that first went forward, then with new detectors"])

slide("F5", "small", "Time and frames", "“Without cached tides” adds tides",
      "getEOPHistoryWithoutCachedTidalCorrection() adds tides to a history built without them",
      ["For a history with `simpleEOP = true`, which has no tidal corrections, the returned history has them."],
      "Histories built with simple EOP.",
      pair("UT1−UTC (s)", ("history without tides", "−0.0033907", OK, ""), ("the one it returns", "−0.0034228", BAD, "")),
      [r"UT1-UTC = -0\.0033907\d+; .*: -0\.0034227"],
      (P + "frames/EOPHistory.java", 275, 279, [277]))

slide("F6", "small", "Time and frames", "Non-interpolating transform interpolates UT1",
      "getNonInterpolatingTransform still interpolates UT1 when tides are on",
      ["`TIRFProvider.getNonInterpolatingProvider` keeps the original UT1 scale, which uses the hourly cache of tidal corrections."],
      "Transforms to Earth-fixed frames with tides.",
      pair("Largest difference from a chain without any cache", ("found", "2.9·10⁻¹⁴ rad", BAD, "on the dates tried")),
      [r"differs from a chain without any cache by up to 2\.853\d+E-14 rad"],
      (P + "frames/TIRFProvider.java", 73, 75, [74]))

slide("F22", "small", "Orbits", "Kepler’s equation fails at e = 0.99999",
      "Kepler’s equation occasionally fails for extremely eccentric circular and equinoctial orbits",
      ["Orbits with e = 0.99999 were shifted by 1 s from 100,000 places. Some shifts end in “unable to compute eccentric … argument from the mean one after 50 iterations”.",
       "No failure was seen at e = 0.9999."],
      "Eccentricities very close to 1.",
      bars("Failures in 100,000 shifts, e = 0.99999", ("EquinoctialOrbit", 7, BAD, "7"), ("CircularOrbit", 3, BAD, "3"), ("KeplerianOrbit", 0, OK, "0")),
      [r"e = 0\.99999, .*CircularOrbit throws 3 times, EquinoctialOrbit 7, KeplerianOrbit 0", r"e = 0\.9999, .*CircularOrbit throws 0 times, EquinoctialOrbit 0"])

slide("F42", "small", "Time and frames", "Pole position depends on the kind of date",
      "The pole from EOPHistory.getPoleCorrection depends on the kind of date",
      ["The version for `AbsoluteDate` interpolates two days with their rates, the one for `FieldAbsoluteDate` four days without rates."],
      "Results with and without automatic differentiation.",
      pair("Largest difference, 1995 to 2026", ("in x of the pole", "0.14 mas", BAD, "about 4 mm on the ground")),
      [r"differ by up to 6\.685e-10 rad \(0\.1379 mas\)"])

slide("F43", "small", "Time and frames", "ENU and NED fail exactly above a pole",
      "ENU and NED fail exactly above a pole when the acceleration is known",
      ["At position (0, 0, 7000 km), Orekit chooses +y as east if the acceleration is unknown. With a known one it throws “cannot normalize a zero norm vector”.",
       "`LofOffset` behaves the same way: `getAttitudeRotation` works there and `getAttitude` throws."],
      "Positions with x = y = 0 exactly.",
      table("Above the pole", ["Call", "Result"],
            [("ENU, acceleration zero", INK), ("rotation", OK)], [("ENU, acceleration known", INK), ("exception", BAD)], [("getAttitudeRotation, ENU or NED", INK), ("rotation", OK)], [("getAttitude, ENU or NED", INK), ("exception", BAD)]),
      [r"acceleration \{0; 0; 0\}: 0\.7071", r"acceleration \{0; 0; -8\}: .*cannot normalize a zero norm vector", r"ENU over the pole: getAttitudeRotation gives an angle.*getAttitude: cannot normalize", r"NED over the pole"])

slide("F2", "small", "Math and time", "new TimeOffset(-1e-20) is not normalized",
      "new TimeOffset(-1e-20) is not normalized",
      ["It holds −1 s and 10¹⁸ attoseconds, one attosecond more than the largest value allowed. It is worth zero but does not behave like zero."],
      "Negative values smaller than half an attosecond.",
      table("new TimeOffset(-1e-20)", ["Call", "Result"], [("toDouble()", INK), ("0.0", OK)], [("isZero()", INK), ("false", BAD)], [("equals(ZERO)", INK), ("false", BAD)], [("compareTo(ZERO)", INK), ("−1", BAD)]),
      [r"-1 s \+ 1000000000000000000 as; isZero = false, toDouble = 0\.0, equals ZERO = false, compareTo ZERO = -1"],
      (P + "time/TimeOffset.java", 249, 253, [253]))

slide("F3", "small", "Math and time", "TimeOffset.divide rounds negatives inconsistently",
      "TimeOffset.divide rounds negative values inconsistently",
      ["Half an attosecond below zero is rounded away from zero, a third of a second below zero towards zero."],
      "Divisions of negative offsets, by one attosecond.",
      table("Division of negative offsets", ["Division", "Result", "Rounded"], [("−1 as ÷ 2", INK), ("−1 as", INK), ("away from zero", BAD)], [("−1 s ÷ 3", INK), ("−0.333333333333333333 s", INK), ("towards zero", BAD)]),
      [r"\(-1 as\) / 2 = -1 s \+ 999999999999999999 as; \(-1 s\) / 3 = -1 s \+ 666666666666666667 as"])

slide("F48", "small", "Math and time", "Root solver weight starts over after 32 steps",
      "A weight in BracketingNthOrderBrentSolver starts over after 32 steps",
      ["The weight is computed with 32-bit integers, so it returns to 0 when one end of the bracket has stayed in place 34 times.",
       "The solver still converges. The points it tries change, and with them the last digits of event dates. A straight line from −100 to 0 with its root at −10⁻¹³ takes 47 evaluations."],
      "Roots almost at one end of a bracket more than 2³⁴ times wider than the accuracy.",
      pair("(1 << p) − 1 for p = 32", ("2³² − 1", "4,294,967,295", OK, ""), ("as an int", "0", BAD, "")),
      [r"47 evaluations.*\(1 << 32\) - 1 = 0"],
      (H + "core/org/hipparchus/analysis/solvers/BracketingNthOrderBrentSolver.java", 241, 246, [244]))

slide("F1", "small", "Math and time", "FastMath.rint(-0.5) loses the sign of zero",
      "FastMath.rint(-0.5) returns 0.0, not −0.0",
      ["Values between −0.5 and 0 keep their sign. Exactly half way, the sign is lost, unlike in `Math.rint`."],
      "The sign of a zero.",
      pair("rint(−0.5)", ("Math", "−0.0", OK, ""), ("FastMath", "0.0", BAD, "")),
      [r"FastMath\.rint\(-0\.5\) = 0\.0, Math\.rint\(-0\.5\) = -0\.0"],
      (H + "core/org/hipparchus/util/FastMath.java", 3826, 3828, [3828]))


# ---------------------------------------------------------------- what the marked source lines do, for each slide with source

WHY = {
    "F76": "`reset` is called after every change of the state. It calls `super.init`, which starts the handler again as for a new propagation.",
    "F77": "`EventSlopeFilter` returns 0 for a value that is not a number. The loop looks for a start where the value is not 0, and never finds one.",
    "F78": "`rateFrameIsA` only looks at `RATE_FRAME`, the key of version 1 of the format. `ANGVEL_FRAME` is not asked for.",
    "F79": "`rawAttitude` was already inverted while the message was read. Here it is inverted again.",
    "F80": "The second argument on this line says that the velocity is in the spacecraft frame. It is always `true`, whatever the message says.",
    "F81": "`missDistance` is a plain number, which is 0 if nothing sets it. It is never null, so this check always passes.",
    "F82": "The parser collects the parameters of both objects in one block and gives this block to every object.",
    "F83": "The manoeuvre is only kept if it is complete. If its last line is missing, it is dropped, and no message says so.",
    "F84": "`mu` is the value that was given to the parser, not the `GM` of the message.",
    "F85": "The anomaly is written under the name `MEAN_ANOMALY`, whichever kind it is.",
    "F86": "The name lacks an N: `UNKOWN` instead of `UNKNOWN`.",
    "F33": "Line 469 sets the rate of the correction, `deltaN0Dot`, to the correction itself, `deltaN0`.",
    "F30": "This turns the orbit with the Earth. It is the same for every satellite: no case handles the geostationary ones.",
    "F31": "Line 517 takes the sidereal time at the start of the day of the result. Line 521 adds the rotation since the start of the day of the message. Across midnight, the 360.99° of one day are counted twice.",
    "F35": "A date more than 512 weeks before the reference date is moved forward by 1,024 weeks, again and again, until it is not.",
    "F44": "Line 410 goes back one second from the entry and takes that as the start of the leap second. For an entry at 12h, this is just before noon.",
    "F7": "Line 472 compares with the entry itself. The version for `AbsoluteDate` first goes back one second, to the start of the leap second.",
    "F40": "Line 631 builds the rotation in one sense (`VECTOR_OPERATOR`). Line 632 passes the published rate unchanged, and `Transform` counts it in the other sense.",
    "F41": "This is the rate at which the position turns. It is used for every type of frame, also for those that follow the velocity.",
    "F39": "The frame is looked up by its name alone. `convention` and `simpleEOP` are not part of the key.",
    "F20": "The angle is always `TRUE` here. The argument `positionAngleType` is not used.",
    "F8": "Backward, `h` is negative, so line 236 gives a negative number. The `max` in line 240 then always takes the other one.",
    "F9": "This copies the list of terms, but both copies hold the same term objects. A periodic term added later is then counted once per copy.",
    "F53": "The ratio of the radii is raised to `halfN`, which is n/2. The terms of degree n change with the power n.",
    "F51": "Each grid ends at the last longitude in the file. Nothing tells the interpolation that the first longitude comes next.",
    "F54": "Line 269 adds the eight values of the calendar day and divides by 8, whatever the time of day.",
    "F11": "The date is set at `BEGIN MONTHLY_FIT`. By then the monthly predictions are also in `set`, so its last date is one of theirs.",
    "F49": "Line 106 only uses the temperature. The humidity in `weather` is not read.",
    "F34": "`jd0 - ref` is in days, but `JULIAN_CENTURY` is in seconds. The result is 86,400 times too small.",
    "F36": "The 10,800 s are the 3 hours between Moscow and UTC. They are taken off a time that is already in UTC, or was never read.",
    "F71": "Line 155 compares two differences without the absolute value of the result. Any negative number is below the threshold, so the pair is accepted.",
    "F66": "Only the start date, `getValidFrom()`, is passed on. The first antenna, in line 139, gets no dates at all.",
    "F68": "A second earthquake starts a new, empty list, valid from its date. The corrections of the first are not copied into it.",
    "F69": "Only the end date is passed on. A later entry then also covers the gap before its own start.",
    "F67": "Line 348 counts every day as 86,400 s. The day with the leap second has 86,401.",
    "F61": "Line 653 sets the factor to 1 for every line of the file. Line 658 reads the real one, but only on the first line.",
    "F62": "With 0 types the loop never runs, so `types` stays empty and the factor applies to nothing.",
    "F26": "The propagator always creates a Hermite interpolator. The method named in the file is not looked at.",
    "F32": "These are starting values for a typical satellite. What the cut file no longer contains keeps them.",
    "F56": "The pattern allows no space between two numbers (`*` means none or more), so one number can be read as two.",
    "F52": "Every number of the map goes into the list of values. None is compared with 9999.",
    "F12": "The table starts out full of NaN. A term without a line in the file keeps it.",
    "F45": "Line 184 records the burn as valid before the date, not at it. The integration restarts at exactly that date, where the engine still counts as off.",
    "F50": "This keeps the index from being too large, but not from being negative. South of the last row it is −1.",
    "F21": "For an inclination of 180° the method gives NaN on purpose, and the position is then computed from it.",
    "F10": "Outside every interval `pieces.get(date)` returns `null`. It is not checked here, and fails when it is used.",
    "F65": "No types are stored for the satellite’s own system, so `types` is `null`. Line 807 then uses it.",
    "F29": "The announced number is only used to stop reading once it is reached. Finding fewer points is not reported.",
    "F37": "The provider only asks for `getTgd()`. For Galileo and BeiDou the delays are stored elsewhere.",
    "F58": "`D1M` is on band 1, but the last word of the line files it under `G02`, which is L2.",
    "F70": "This takes the number of the vehicle, here G061, as if it were the number the satellite transmits, G02.",
    "F13": "The check compares the largest order found, 4, with the one asked for, 5, and takes this for missing data.",
    "F5": "Line 277 always passes the tidal corrections, also if the original history has none.",
    "F6": "Line 74 removes the cache from the Earth orientation data, but passes the old `ut1`, which still uses it.",
    "F2": "The tiny fraction rounds to 0, so `attoSeconds` becomes a full second. It is not carried over to `seconds`.",
    "F48": "`1 << p` is a 32-bit number. For p = 32 it is 1 again, so the weight is 0.",
    "F72": "The new state gets the matrix as it was before the impulse: it is among the values of `getAdditionalDataValues()`.",
    "F73": "The list ties parameters of the same name together and gives them one value. Here these are the μ of the orbit and that of the gravity field.",
    "F1": "For −0.5, `y` is −1. Adding 1.0 gives 0.0, without the minus sign.",
}
for s in SLIDES: s["why"] = WHY.get(s["id"])
