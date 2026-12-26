package org.orekit.rust;

import java.io.IOException;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.bodies.*;
import org.orekit.models.earth.displacement.PsdCorrection;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/**
 * Displacement of stations by solid tides and by ocean loading (IERS 2010 conventions), for many stations and dates at a
 * time. Results are three doubles (m, Earth frame) for every station at the first date, then at the next.
 */
public final class RustDisplacement {
    private static final MethodHandle SOLID = Native.bind("orekit_rs_solid_displacement",
        FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, ADDRESS, JAVA_INT, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_INT));
    private static final MethodHandle NEW = Native.bind("orekit_rs_ocean_loading_new", FunctionDescriptor.of(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));
    private static final MethodHandle FREE = Native.bind("orekit_rs_ocean_loading_free", FunctionDescriptor.ofVoid(ADDRESS));
    private static final MethodHandle SITE = Native.bind("orekit_rs_ocean_site", FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, JAVA_LONG));
    private static final MethodHandle OCEAN = Native.bind("orekit_rs_ocean_displacement",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_DOUBLE, JAVA_DOUBLE, JAVA_LONG, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, JAVA_INT));

    private static final MethodHandle TECTONIC = Native.bind("orekit_rs_tectonic_displacement", FunctionDescriptor.ofVoid(ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));
    private static final MethodHandle SEISMIC = Native.bind("orekit_rs_post_seismic_displacement", FunctionDescriptor.of(JAVA_INT, JAVA_LONG, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS));

    private RustDisplacement() { }

    /** By the motion of a plate with a velocity (m/s) since a date, for one station at {@code n} dates. */
    public static void tectonic(AbsoluteDate since, Vector3D velocity, long n, MemorySegment epochs, MemorySegment out) {
        RustTroposphere.check(n, epochs, 2); RustTroposphere.check(n, out, 3);
        try (Arena arena = Arena.ofConfined()) { TECTONIC.invokeExact(RustTles.epochs(arena, List.of(since)), arena.allocateFrom(JAVA_DOUBLE, velocity.toArray()), n, epochs, out); }
        catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /**
     * By earthquakes, for one station at {@code n} dates, each from its date on. Orekit keeps only the motions of the last earthquake when it reads SINEX files; {@code onlyLast} does the same.
     */
    public static void postSeismic(List<PsdCorrection> motions, boolean onlyLast, GeodeticPoint station, long n, MemorySegment epochs, MemorySegment out) {
        RustTroposphere.check(n, epochs, 2); RustTroposphere.check(n, out, 3);
        try (Arena arena = Arena.ofConfined()) {
            RustTroposphere.status((int) SEISMIC.invokeExact((long) motions.size(), motions(arena, motions), onlyLast ? 1 : 0, arena.allocateFrom(JAVA_DOUBLE, station.getLatitude(), station.getLongitude(), station.getAltitude()), n, epochs, out));
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    private static MemorySegment motions(Arena arena, List<PsdCorrection> motions) {
        MemorySegment all = arena.allocate(40L * motions.size() + 8, 8);
        for (int i = 0; i < motions.size(); i++) {
            PsdCorrection m = motions.get(i);
            MemorySegment at = all.asSlice(40L * i, 40);
            at.set(JAVA_INT, 0, m.getAxis().ordinal());
            at.set(JAVA_INT, 4, m.getEvolution() == PsdCorrection.TimeEvolution.LOG ? 1 : 0);
            MemorySegment.copy(RustTles.epochs(arena, List.of(m.getEarthquakeDate())), 0, at, 8, 16);
            at.set(JAVA_DOUBLE, 24, m.getAmplitude());
            at.set(JAVA_DOUBLE, 32, m.getRelaxationTime());
        }
        return all;
    }

    /** What moves a station in measurements, as a {@code StationDisplacement} of an {@code EarthBasedStation}. An ephemeris and the sites must stay open while it is used. The numbers are explained in src/ffi/measurements.rs. */
    public record Move(int kind, int flag, AbsoluteDate since, double[] given, RustEphemeris ephemeris, Ocean ocean, List<PsdCorrection> motions) {
        static final int SIZE = 80;

        /** TidalDisplacement; the ephemeris needs the Sun and the Moon. */
        public static Move tides(RustEphemeris ephemeris, double earthRadius, double sunEarthSystemMassRatio, double earthMoonMassRatio, boolean removePermanent) {
            return new Move(0, removePermanent ? 1 : 0, AbsoluteDate.J2000_EPOCH, new double[] {earthRadius, sunEarthSystemMassRatio, earthMoonMassRatio}, ephemeris, null, List.of());
        }
        /** OceanLoading with the coefficients of one of the sites. */
        public static Move ocean(Ocean sites, int site) { return new Move(1, site, AbsoluteDate.J2000_EPOCH, new double[3], null, sites, List.of()); }
        /** TectonicsDisplacement. */
        public static Move plate(AbsoluteDate since, Vector3D velocity) { return new Move(2, 0, since, velocity.toArray(), null, null, List.of()); }
        /** PostSeismicDeformation; see {@link #postSeismic} for {@code onlyLast}. */
        public static Move earthquakes(List<PsdCorrection> motions, boolean onlyLast, GeodeticPoint station) {
            return new Move(3, onlyLast ? 1 : 0, AbsoluteDate.J2000_EPOCH, new double[] {station.getLatitude(), station.getLongitude(), station.getAltitude()}, null, null, motions);
        }

        void write(Arena arena, MemorySegment o) {
            o.set(JAVA_INT, 0, kind);
            o.set(JAVA_INT, 4, flag);
            MemorySegment.copy(RustTles.epochs(arena, List.of(since)), 0, o, 8, 16);
            MemorySegment.copy(given, 0, o, JAVA_DOUBLE, 24, 3);
            o.set(ADDRESS, 48, ephemeris == null ? MemorySegment.NULL : ephemeris.handle);
            o.set(ADDRESS, 56, ocean == null ? MemorySegment.NULL : ocean.handle);
            o.set(ADDRESS, 64, RustDisplacement.motions(arena, motions));
            o.set(JAVA_LONG, 72, motions.size());
        }
    }

    /** By solid tides. The arguments before the dates are those of Orekit's TidalDisplacement; the ephemeris needs the Sun and the Moon. */
    public static void solid(RustContext ctx, RustEphemeris ephemeris, double earthRadius, double sunEarthSystemMassRatio, double earthMoonMassRatio, boolean removePermanent,
            long dates, MemorySegment epochs, long n, MemorySegment points, MemorySegment out, int threads) {
        RustTroposphere.check(dates, epochs, 2); RustTroposphere.check(n, points, 3); RustTroposphere.check(dates * n, out, 3);
        try (Arena arena = Arena.ofConfined()) {
            SOLID.invokeExact(ctx.handle, ephemeris.handle, arena.allocateFrom(JAVA_DOUBLE, earthRadius, sunEarthSystemMassRatio, earthMoonMassRatio), removePermanent ? 1 : 0,
                dates, epochs, n, points, out, threads);
        } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** Ocean loading at the sites of a BLQ file. */
    public static final class Ocean implements AutoCloseable {
        private final MemorySegment handle;
        private final int size;

        public Ocean(Path file) throws IOException { this(Files.readAllBytes(file), file.toString(), null); }

        /** A file read strictly, or as {@code how} says. */
        public Ocean(byte[] text, String file, RustReading how) throws IOException {
            long line;
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment count = arena.allocate(8, 8), bad = arena.allocate(8, 8);
                handle = (MemorySegment) NEW.invokeExact(arena.allocateFrom(JAVA_BYTE, text), (long) text.length, count, bad, RustReading.handle(how));
                line = bad.get(JAVA_LONG, 0);
                size = Math.toIntExact(count.get(JAVA_LONG, 0));
            } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            if (handle.address() == 0) throw new IOException("cannot read " + file + ", line " + line);
        }

        /** Number of sites. */
        public int size() { return size; }

        public GeodeticPoint site(int i) { double[] p = place(i); return new GeodeticPoint(p[0], p[1], p[2]); }

        /** Latitude and longitude (rad) and altitude (m), as they are in Rust; a {@link GeodeticPoint} would bring them into their usual range. */
        double[] place(int i) {
            double[] p = new double[3];
            read(i, p);
            return p;
        }

        public String name(int i) { return read(i, new double[3]); }

        private String read(int i, double[] place) {
            try (Arena arena = Arena.ofConfined()) {
                MemorySegment p = arena.allocate(24, 8), name = arena.allocate(1000);
                long length = (long) SITE.invokeExact(handle, (long) i, p, name, 1000L);
                if (length < 0) throw new IndexOutOfBoundsException(i);
                MemorySegment.copy(p, JAVA_DOUBLE, 0, place, 0, 3);
                return new String(name.asSlice(0, Math.min(length, 1000)).toArray(JAVA_BYTE), StandardCharsets.UTF_8);
            } catch (Throwable t) { throw RustTroposphere.wrap(t); }
        }

        /** Displacements of points, each belonging to the site whose number (an int) is in {@code sites}. */
        public void displacement(RustContext ctx, OneAxisEllipsoid earth, long dates, MemorySegment epochs, long n, MemorySegment points, MemorySegment sites, MemorySegment out, int threads) {
            RustTroposphere.check(dates, epochs, 2); RustTroposphere.check(n, points, 3); RustTroposphere.check(dates * n, out, 3);
            if (sites.byteSize() < 4 * n) throw new IllegalArgumentException("segment too small");
            int rc;
            try { rc = (int) OCEAN.invokeExact(ctx.handle, handle, earth.getEquatorialRadius(), earth.getFlattening(), dates, epochs, n, points, sites, out, threads); }
            catch (Throwable t) { throw RustTroposphere.wrap(t); }
            if (rc != 0) throw new IllegalArgumentException("no such site");
        }

        @Override public void close() { try { FREE.invokeExact(handle); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }
    }
}
