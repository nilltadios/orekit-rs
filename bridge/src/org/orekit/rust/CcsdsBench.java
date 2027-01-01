package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.orekit.rust.RustCcsds.Kind;

import static java.lang.foreign.ValueLayout.*;

/**
 * Time to read and write CCSDS messages, and the memory they take once read: for Orekit the growth of the heap after garbage
 * collection, for Rust that of the memory taken from the C library.
 */
public final class CcsdsBench {
    interface Job { Object run() throws IOException; }

    static double best(Job job) throws IOException {
        double best = Double.POSITIVE_INFINITY;
        long end = System.nanoTime() + 1_500_000_000L;
        for (int i = 0; i < 10 || System.nanoTime() < end; i++) {
            long t = System.nanoTime();
            job.run();
            best = Math.min(best, 1e-6 * (System.nanoTime() - t));
        }
        return best;
    }

    static long heap() throws InterruptedException {
        for (int i = 0; i < 3; i++) { System.gc(); Thread.sleep(30); }
        return Runtime.getRuntime().totalMemory() - Runtime.getRuntime().freeMemory();
    }

    private static final MethodHandle MALLINFO = Linker.nativeLinker().downcallHandle(Linker.nativeLinker().defaultLookup().find("mallinfo2").orElseThrow(),
        FunctionDescriptor.of(MemoryLayout.structLayout(MemoryLayout.sequenceLayout(10, JAVA_LONG))));

    /** Bytes in use, in blocks of the heap of the C library or mapped on their own. */
    static long process() {
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment info = (MemorySegment) MALLINFO.invokeExact((SegmentAllocator) arena);
            return info.getAtIndex(JAVA_LONG, 4) + info.getAtIndex(JAVA_LONG, 7);
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    static void bench(String what, CcsdsParity.Input f, int copies) throws Throwable {
        double[] read = TleBench.inTurn(() -> best(() -> CcsdsParity.java(f)), () -> best(() -> { try (RustCcsds r = CcsdsParity.rust(f)) { return r; } }));
        double java = read[0], rust = read[1];
        List<Object> messages = new ArrayList<>(copies);
        long before = heap();
        for (int i = 0; i < copies; i++) messages.add(CcsdsParity.java(f));
        double heap = (heap() - before) / 1024.0 / copies;
        messages.clear();
        List<RustCcsds> own = new ArrayList<>(copies);
        before = process();
        for (int i = 0; i < copies; i++) own.add(CcsdsParity.rust(f));
        double memory = (process() - before) / 1024.0 / copies;
        for (RustCcsds r : own) r.close();
        System.out.printf("%s, %,d kB: read %.3f ms, Rust %.3f ms (%.0fx); memory %,.1f kB, Rust %,.1f kB (%.1fx)", what, f.text().length / 1024, java, rust, java / rust, heap, memory, heap / memory);
        if (f.kind() != Kind.APM && f.kind() != Kind.OCM) {
            Object message = CcsdsParity.java(f);
            try (RustCcsds r = CcsdsParity.rust(f)) {
                double[] write = TleBench.inTurn(() -> best(() -> CcsdsParity.write(message, RustCcsds.Style.TEXT, 0)), () -> best(() -> r.write(RustCcsds.Style.TEXT, 0)));
                java = write[0];
                rust = write[1];
            }
            System.out.printf("; write %.3f ms, Rust %.3f ms (%.0fx)", java, rust, java / rust);
        }
        System.out.println();
    }

    static CcsdsParity.Input file(Kind kind, String name) throws IOException {
        return new CcsdsParity.Input(kind, name, Files.readAllBytes(Path.of(System.getProperty("orekit.repo"), "src/test/resources/ccsds", name)));
    }

    static CcsdsParity.Input table(Kind kind, String head, String tail, int rows, String[] keys, int columns) {
        SplittableRandom random = new SplittableRandom(1);
        StringBuilder s = new StringBuilder(head);
        for (int i = 0; i < rows; i++) {
            if (keys.length > 0) s.append(keys[i % keys.length]).append(" = ");
            s.append(String.format(Locale.ROOT, "2021-12-%02dT%02d:%02d:%02d.%03d", 1 + i / 86400, i / 3600 % 24, i / 60 % 60, i % 60, random.nextInt(1000)));
            for (int j = 0; j < columns; j++) s.append(String.format(Locale.ROOT, " %.9f", random.nextDouble(-1, 1) * (columns == 6 ? j < 3 ? 7000 : 7 : 1)));
            s.append('\n');
        }
        return new CcsdsParity.Input(kind, "made-up", s.append(tail).toString().getBytes(StandardCharsets.UTF_8));
    }

    public static void main(String[] args) throws Throwable {
        CcsdsParity.start();
        String start = "CREATION_DATE = 2021-04-13T08:41:42\nORIGINATOR = X\nMETA_START\nTIME_SYSTEM = UTC\n";
        bench("OPM", file(Kind.OPM, "odm/opm/OPMExample2.txt"), 2000);
        bench("OMM", file(Kind.OMM, "odm/omm/OMMExample2.txt"), 2000);
        bench("CDM", file(Kind.CDM, "cdm/CDMExample1.txt"), 2000);
        bench("CDM in XML", file(Kind.CDM, "cdm/CDMExample1.xml"), 2000);
        bench("TDM of 100,000 observations", table(Kind.TDM, "CCSDS_TDM_VERS = 2.0\n" + start + "PARTICIPANT_1 = A\nRANGE_UNITS = km\nMETA_STOP\nDATA_START\n", "DATA_STOP\n", 100_000,
            new String[] {"ANGLE_1", "ANGLE_2", "RANGE", "DOPPLER_INSTANTANEOUS"}, 1), 5);
        bench("AEM of 50,000 quaternions", table(Kind.AEM, "CCSDS_AEM_VERS = 2.0\n" + start + "OBJECT_NAME = A\nOBJECT_ID = 2100-017F\nREF_FRAME_A = EME2000\nREF_FRAME_B = SC_BODY_1\n"
            + "START_TIME = 2021-12-01T00:00:00\nSTOP_TIME = 2021-12-03T00:00:00\nATTITUDE_TYPE = QUATERNION\nMETA_STOP\nDATA_START\n", "DATA_STOP\n", 50_000, new String[0], 4), 5);
        bench("OCM of 50,000 states", table(Kind.OCM, "CCSDS_OCM_VERS = 3.0\n" + start + "EPOCH_TZERO = 2021-12-01T00:00:00\nMETA_STOP\nTRAJ_START\nTRAJ_REF_FRAME = TOD\nTRAJ_TYPE = CARTPV\n",
            "TRAJ_STOP\n", 50_000, new String[0], 6), 5);
    }
}
