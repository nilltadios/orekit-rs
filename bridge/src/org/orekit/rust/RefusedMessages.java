package org.orekit.rust;

import java.util.List;
import java.util.Map;
import java.util.function.BiConsumer;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.data.DataContext;
import org.orekit.files.ccsds.definitions.*;
import org.orekit.files.ccsds.ndm.ParsedUnitsBehavior;
import org.orekit.files.ccsds.section.Metadata;
import org.orekit.files.ccsds.utils.ContextBinding;
import org.orekit.files.ccsds.utils.lexical.*;
import org.orekit.frames.Frame;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.units.Unit;

/** The parts of {@link RefusalsParity} about the frames and satellites that messages name. */
final class RefusedMessages {
    private static final AbsoluteDate DATE = new AbsoluteDate(2003, 5, 7, TimeScalesFactory.getTAI());
    private static final List<String> FRAMES = List.of("GCRF", "EME2000", "J2000", "TEME", "TOD", "GTOD", "TDR", "GRC", "ITRF", "ITRF2014", "ITRF-97", "ITRF2008", "ITRF1789", "WGS84", "TNW", "RSW_ROTATING", "LVLH", "NSW_ROTATING", "NSW_INERTIAL",
        "PQW_INERTIAL", "SEZ_ROTATING", "SEZ_INERTIAL", "VNC_INERTIAL", "SC_BODY", "SC_BODY_1", "GYRO 2", "CSS_A", "STARTRACKER_7", "nowhere", "MADE UP");
    private static final List<String> CENTERS = List.of("EARTH", "EARTH", "PHOBOS", "nowhere");

    /** Gives access to the launch of a satellite. */
    private static final class Named extends Metadata {
        Named() { super(TimeSystem.UTC, new OrekitCcsdsFrameMapper()); }
        void launch(String id) { getLaunchYear(id); getLaunchNumber(id); getLaunchPiece(id); }
    }

    private RefusedMessages() { }

    static void add(Map<String, BiConsumer<RefusalsParity.Part, Integer>> parts) {
        parts.put("frames of messages", (p, n) -> { for (int i = 0; i < n / 10; i++) frame(p); });
        parts.put("changes between frames of messages", (p, n) -> { for (int i = 0; i < n / 10; i++) change(p); });
        parts.put("designators", (p, n) -> { for (int i = 0; i < n / 10; i++) designator(p); });
    }

    /** A frame as the readers take it from a message. Without conventions these only say that they cannot read the name, so there it is given to the function that they call. */
    private static FrameFacade read(String name, boolean conventions) {
        if (!conventions) return FrameFacade.parse(read(name, true).getName(), null, true, DataContext.getDefault(), true, true, true);
        FrameFacade[] out = new FrameFacade[1];
        ContextBinding context = new ContextBinding(() -> IERSConventions.IERS_2010, () -> true, DataContext::getDefault, () -> ParsedUnitsBehavior.CONVERT_COMPATIBLE, () -> null, () -> TimeSystem.UTC, () -> 0, () -> 1);
        new ParseToken(TokenType.ENTRY, "FRAME", name, Unit.NONE, 1, "x").processAsFrame(f -> out[0] = f, context, true, true, true);
        return out[0];
    }

    /** The frame of a name, without conventions alone, otherwise also around a center. */
    private static void frame(RefusalsParity.Part p) {
        String name = p.some(FRAMES), center = p.one(4) ? "" : p.some(CENTERS).toUpperCase(java.util.Locale.US);
        boolean conventions = !p.one(3);
        p.ask("message frame", () -> {
            FrameFacade frame = read(name, conventions);
            CenterName known = center.equals("EARTH") ? CenterName.EARTH : null;
            BodyFacade body = center.isEmpty() ? null : known != null ? BodyFacade.create(known) : new BodyFacade(center, null);
            if (conventions) new OrekitCcsdsFrameMapper().buildCcsdsFrame(body, frame, null); else new OrekitCcsdsFrameMapper().buildCcsdsFrame(frame, null);
        }, conventions, name, center);
    }

    private static void change(RefusalsParity.Part p) {
        String from = p.some(FRAMES), to = p.some(FRAMES), over = p.some(List.of("GCRF", "EME2000", "TEME", "ITRF2014", "TOD", "GTOD"));
        PVCoordinates state = new PVCoordinates(new Vector3D(7e6, p.within(-1e6, 1e6), 1e5), new Vector3D(10, 7e3, p.within(-3e3, 3e3)));
        p.ask("message change", () -> {
            Frame pivot = read(over, true).asFrame().orElseThrow();
            FrameFacade.getTransform(read(from, true), read(to, true), pivot, DATE, (date, frame) -> new TimeStampedPVCoordinates(date, state));
        }, from, to, over, DATE, state.getPosition(), state.getVelocity());
    }

    /** The designator of a launch, with some of its letters changed. */
    private static void designator(RefusalsParity.Part p) {
        StringBuilder id = new StringBuilder(p.some(List.of("1998-067A", "2021-012ABC", "1957-001B", "", "UNKNOWN", "98067A")));
        for (int i = p.below(3); i > 0 && !id.isEmpty(); i--) {
            int at = p.below(id.length());
            char c = "0123456789ABCabc- _é٣".charAt(p.below(21));
            switch (p.below(3)) { case 0 -> id.setCharAt(at, c); case 1 -> id.insert(at, c); default -> id.deleteCharAt(at); }
        }
        p.ask("designator", () -> new Named().launch(id.toString()), id);
    }
}
