package org.orekit.rust;

import java.nio.*;
import java.nio.file.*;
import java.util.List;
import org.orekit.bodies.LazyLoadedCelestialBodies;
import org.orekit.data.*;
import org.orekit.frames.FramesFactory;
import org.orekit.time.*;

/** Write DE440 in big-endian order, then visit the beginning and end repeatedly. */
public final class EphemerisOrderParity {
    public static void main(String[] args) throws Throwable {
        byte[] bytes = Files.readAllBytes(Setup.ephemeris(Setup.orekitData()));
        var little = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
        if (little.getInt(2840) != 440) throw new AssertionError("expected little-endian DE440");
        int size = DataSetParity.size(little);
        int extra = 2856 + 6 * (little.getInt(2676) - 400);
        var big = ByteBuffer.wrap(bytes);
        for (int i = 2652; i < 2676; i += 8) big.putLong(i, little.getLong(i));
        big.putInt(2676, little.getInt(2676));
        for (int i = 2680; i < 2696; i += 8) big.putLong(i, little.getLong(i));
        for (int i = 2696; i < 2856; i += 4) big.putInt(i, little.getInt(i));
        // Indices of the lunar angular velocity and the TT-TDB series follow the extra constant names.
        for (int i = extra; i < extra + 24; i += 4) big.putInt(i, little.getInt(i));
        for (int i = size; i < bytes.length; i += 8) big.putLong(i, little.getLong(i));
        var tdb = TimeScalesFactory.getTDB();
        var start = AbsoluteDate.createJDDate((int) big.getDouble(2652), 43200, tdb);
        var end = AbsoluteDate.createJDDate((int) big.getDouble(2660), 43200, tdb);
        var dates = List.of(start, start.shiftedBy(1e-6), end.shiftedBy(-1e-6), end, end, end.shiftedBy(-1),
                            start.shiftedBy(1), start);
        Path dir = Files.createTempDirectory("de440");
        Path file = dir.resolve("unxp1990.440");
        long failures;
        try {
            Files.write(file, bytes);
            var manager = new DataProvidersManager();
            manager.addProvider(new DirectoryCrawler(dir.toFile()));
            var bodies = new LazyLoadedCelestialBodies(manager, TimeScalesFactory.getTimeScales(), FramesFactory.getGCRF());
            failures = BodyParity.compare(file, start, end, dates, bodies::getBody);
        } finally {
            Files.deleteIfExists(file);
            Files.deleteIfExists(dir);
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        if (failures != 0) System.exit(1);
    }
}
