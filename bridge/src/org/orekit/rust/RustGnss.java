package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.orekit.bodies.CelestialBodyFactory;
import org.orekit.gnss.SatelliteSystem;
import org.orekit.orbits.KeplerianOrbit;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Broadcast orbits and clocks computed in Rust, with the results of {@code GNSSPropagator}, {@code SBASPropagator} and
 * {@code ClockCorrectionsProvider}; GLONASS orbits as from {@code GLONASSNumericalPropagator}; and files read in Rust, with the
 * results of {@code RinexNavigationParser}, {@code YUMAParser} and {@code SEMParser}.
 */
public final class RustGnss implements AutoCloseable {
    /** Bytes per message with Keplerian elements, and per GLONASS or SBAS message; the layouts are those of the Rust side. */
    public static final long BROADCAST = 312, STATE = 128;
    static final List<SatelliteSystem> SYSTEMS =
        List.of(SatelliteSystem.GPS, SatelliteSystem.GALILEO, SatelliteSystem.BEIDOU, SatelliteSystem.QZSS, SatelliteSystem.NAVIC);
    /** Message types; Galileo and BeiDou messages from RINEX before version 4 have none. */
    static final List<String> TYPES = List.of("", "LNAV", "CNAV", "CNV1", "CNV2", "CNV3", "INAV", "FNAV", "D1", "D2", "L1NV");

    private static final MethodHandle READ = Native.bind("orekit_rs_gnss_read",
        FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_gnss_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle MESSAGES = Native.bind("orekit_rs_gnss_messages", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_INT, ADDRESS));
    private static final MethodHandle STATES = Native.bind("orekit_rs_gnss_states",
        FunctionDescriptor.of(JAVA_INT, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle CLOCKS = Native.bind("orekit_rs_gnss_clocks",
        FunctionDescriptor.of(JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));

    private static final MethodHandle GLONASS = Native.bind("orekit_rs_glonass_states",
        FunctionDescriptor.ofVoid(ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));

    /** Kinds of files, in the order of the Rust side; the last two are almanacs. */
    public enum Format { RINEX, YUMA, SEM }

    private final Arena arena = Arena.ofShared();
    /** Messages in the order of the file: with Keplerian elements, from GLONASS, and from SBAS. */
    public final MemorySegment broadcasts, glonass, sbas;

    /** Reads a RINEX navigation file. Week numbers below one cycle are read as Orekit does with the same Earth orientation data. */
    public RustGnss(RustContext context, byte[] file) throws IOException { this(context, Format.RINEX, file, null); }

    /** Reads a file; {@code rollover} is the counterpart of {@link GNSSDate#setRolloverReference}, or null for the same as Orekit. */
    public RustGnss(RustContext context, Format format, byte[] file, DateComponents rollover) throws IOException { this(context, format, file, rollover, null); }

    /** Reads a file as {@code how} says, which gets the problems; strictly if it is null. */
    public RustGnss(RustContext context, Format format, byte[] file, DateComponents rollover, RustReading how) throws IOException {
        MemorySegment[] kinds = new MemorySegment[3];
        String reason = null;
        try (Arena local = Arena.ofConfined()) {
            MemorySegment text = local.allocate(400);
            MemorySegment handle = (MemorySegment) READ.invokeExact(context.handle, format.ordinal(), local.allocateFrom(JAVA_BYTE, file), (long) file.length,
                rollover == null ? Integer.MIN_VALUE : rollover.getJ2000Day(), text, text.byteSize(), RustReading.handle(how));
            if (handle.address() == 0) reason = text.getString(0, StandardCharsets.UTF_8);
            else {
                for (int kind = 0; kind < 3; kind++) {
                    long n = (long) MESSAGES.invokeExact(handle, kind, MemorySegment.NULL);
                    kinds[kind] = arena.allocate(n * (kind == 0 ? BROADCAST : STATE), 8);
                    n = (long) MESSAGES.invokeExact(handle, kind, kinds[kind]);
                }
                FREE.invokeExact(handle);
            }
        } catch (Throwable t) { throw new IllegalStateException(t); }
        if (reason != null) { arena.close(); throw new IOException(reason); }
        broadcasts = kinds[0]; glonass = kinds[1]; sbas = kinds[2];
    }

    @Override public void close() { arena.close(); }

    /** Copies what the orbit and the clock need from Orekit's messages. */
    public static MemorySegment messages(SegmentAllocator arena, List<? extends GNSSOrbitalElements<?>> messages) {
        MemorySegment out = arena.allocate(BROADCAST * messages.size(), 8);
        for (int i = 0; i < messages.size(); i++) out.asSlice(BROADCAST * i, BROADCAST).copyFrom(MemorySegment.ofArray(fields(messages.get(i))));
        return out;
    }

    /** One message as the 39 words of the Rust structure. */
    static long[] fields(GNSSOrbitalElements<?> m) {
        KeplerianOrbit o = m.getOrbit();
        int issue = 0;
        double accuracy = Double.NaN, health = 0, delay1 = 0, delay2 = 0;
        String type = m.getType() == null ? "" : m.getType();
        GNSSDate sent = m instanceof AbstractNavigationMessage<?> a ? a.getTransmissionTime() : null;
        switch (m) {
            case LegacyNavigationMessage<?> l -> { issue = l.getIODE(); accuracy = l.getSvAccuracy(); health = l.getSvHealth(); }
            case CivilianNavigationMessage<?> c -> health = c.getSvHealth();
            case GalileoNavigationMessage g -> { issue = g.getIODNav(); accuracy = g.getSisa(); health = g.getSvHealth(); delay1 = g.getBGDE1E5a(); delay2 = g.getBGDE5bE1(); }
            case BeidouLegacyNavigationMessage b -> { issue = b.getAODE(); accuracy = b.getSvAccuracy(); health = b.getSatH1(); delay1 = b.getTGD1(); delay2 = b.getTGD2(); }
            case BeidouCivilianNavigationMessage b -> { issue = b.getIODE(); health = b.getHealth(); delay1 = b.getTgdB1Cp(); delay2 = b.getTgdB2ap(); }
            case NavICL1NvNavigationMessage n -> health = n.getL1SpsHealth();
            case GPSAlmanac a -> health = a.getHealth();
            default -> { }
        }
        double[] v = {o.getA(), o.getE(), o.getI(), o.getPeriapsisArgument(), o.getRightAscensionOfAscendingNode(), o.getMeanAnomaly(),
            m.getADot(), m.getIDot(), m.getOmegaDot(), m.getDeltaN0(), m.getDeltaN0Dot(), m.getCuc(), m.getCus(), m.getCrc(), m.getCrs(), m.getCic(), m.getCis(),
            m.getAf0(), m.getAf1(), m.getAf2(), m.getTgd(), delay1, delay2, accuracy, health};
        long[] w = new long[(int) (BROADCAST / 8)];
        // the dates of a message read from a file can carry another system
        int system = switch (m) {
            case GalileoNavigationMessage g -> 1;
            case BeidouLegacyNavigationMessage b -> 2;
            case BeidouCivilianNavigationMessage b -> 2;
            case QZSSLegacyNavigationMessage q -> 3;
            case QZSSCivilianNavigationMessage q -> 3;
            case NavICLegacyNavigationMessage n -> 4;
            case NavICL1NvNavigationMessage n -> 4;
            default -> Math.max(0, SYSTEMS.indexOf(m.getTimeOfEphemeris().getSystem()));
        };
        w[0] = system | (long) TYPES.indexOf(type) << 32;
        w[1] = m.getPrn() & 0xFFFFFFFFL | (long) issue << 32;
        int k = 2;
        for (GNSSDate d : new GNSSDate[] {m.getTimeOfEphemeris(), m.getTimeOfClock(), sent}) {
            if (d == null) { w[k] = Long.MIN_VALUE; w[k + 1] = Double.doubleToLongBits(Double.NaN); w[k + 3] = -0xFF; k += 4; continue; }
            w[k++] = d.getWeekNumber();
            w[k++] = Double.doubleToLongBits(d.getSecondsInWeek());
            w[k++] = d.getDate().getSeconds();
            w[k++] = d.getDate().getAttoSeconds();
        }
        for (double x : v) w[k++] = Double.doubleToLongBits(x);
        return w;
    }

    /**
     * States (x, y, z, vx, vy, vz) of satellites at dates (see {@link RustTles#epochs}), all dates of the first satellite first.
     * @param messages with Keplerian elements, or from SBAS satellites if {@code sbas}
     * @param transforms from {@link RustFrames#transforms}, one per date, to the frame wanted; null for Earth-fixed states
     */
    public static void states(boolean sbas, MemorySegment messages, long dates, MemorySegment epochs, MemorySegment transforms, MemorySegment out, int threads) {
        long n = messages.byteSize() / (sbas ? STATE : BROADCAST);
        if (epochs.byteSize() < 16 * dates || out.byteSize() < 48 * n * dates || transforms != null && transforms.byteSize() < 56 * dates)
            throw new IllegalArgumentException("buffer too small");
        int rc;
        MemorySegment spins = transforms == null ? MemorySegment.NULL : transforms;
        try { rc = (int) STATES.invokeExact(sbas ? 1 : 0, n, messages, dates, epochs, spins, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
        if (rc != 0) throw new IllegalArgumentException("not a broadcast message");
    }

    /** Clock corrections (s) for the inertial {@code states}: polynomial, relativistic effect of the eccentricity, group delay. */
    public static void clocks(MemorySegment messages, long dates, MemorySegment epochs, MemorySegment states, MemorySegment out, int threads) {
        long n = messages.byteSize() / BROADCAST;
        if (epochs.byteSize() < 16 * dates || states.byteSize() < 48 * n * dates || out.byteSize() < 24 * n * dates) throw new IllegalArgumentException("buffer too small");
        int rc;
        try { rc = (int) CLOCKS.invokeExact(n, messages, dates, epochs, states, out, threads); } catch (Throwable t) { throw new IllegalStateException(t); }
        if (rc != 0) throw new IllegalArgumentException("not a broadcast message");
    }

    /**
     * Earth-fixed states (frame PZ-90.11) of GLONASS satellites by numerical integration, each from its message through the dates,
     * which should be in order; the same as from one {@code GLONASSNumericalPropagator} asked for one date after the other.
     * @param step integration step (s)
     */
    public static void glonass(RustContext context, MemorySegment messages, double step, long dates, MemorySegment epochs, MemorySegment out, int threads) {
        long n = messages.byteSize() / STATE;
        if (epochs.byteSize() < 16 * dates || out.byteSize() < 48 * n * dates) throw new IllegalArgumentException("buffer too small");
        try (Arena local = Arena.ofConfined()) {
            MemorySegment settings = local.allocateFrom(JAVA_DOUBLE, step, CelestialBodyFactory.getMoon().getGM(), CelestialBodyFactory.getSun().getGM());
            GLONASS.invokeExact(context.handle, n, messages, settings, dates, epochs, out, threads);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
