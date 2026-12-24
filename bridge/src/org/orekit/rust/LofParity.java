package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.frames.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

import static java.lang.foreign.ValueLayout.*;

/** Compares every local orbital frame of LOFType with Orekit, bit for bit, with and without a known acceleration. */
public final class LofParity {
    static PVCoordinates state(SplittableRandom r, int i, boolean accelerated) {
        double mu = 3.986004415e14;
        double[] special = {0, 1e-9, Math.PI / 2, Math.PI, -Math.PI / 2};
        // equatorial, polar and retrograde orbits, satellites on an axis, and arbitrary states
        double incl = i % 4 == 0 ? special[r.nextInt(5)] : Math.PI * r.nextDouble(), along = i % 3 == 0 ? special[r.nextInt(5)] : 6.3 * r.nextDouble();
        Rotation plane = new Rotation(Vector3D.PLUS_K, i % 5 == 0 ? 0 : 6.3 * r.nextDouble(), RotationConvention.VECTOR_OPERATOR)
            .compose(new Rotation(Vector3D.PLUS_I, incl, RotationConvention.VECTOR_OPERATOR), RotationConvention.VECTOR_OPERATOR);
        double radius = 6.6e6 + 4e7 * r.nextDouble(), slope = i % 7 == 0 ? 0 : 0.6 * r.nextDouble() - 0.3;
        Vector3D p = plane.applyTo(new Vector3D(radius * Math.cos(along), radius * Math.sin(along), 0));
        Vector3D v = plane.applyTo(new Vector3D(-Math.sin(along + slope), Math.cos(along + slope), 0)).scalarMultiply(Math.sqrt(mu / radius) * (0.8 + 0.5 * r.nextDouble()));
        // exactly in the equator, with zeros of either sign
        if (i % 11 == 0) { double z = r.nextBoolean() ? 0.0 : -0.0; p = new Vector3D(p.getX(), p.getY(), z); v = new Vector3D(v.getX(), v.getY(), z); }
        // exactly above the y axis, or a pole, there also straight up
        if (i % 13 == 1) p = new Vector3D(0, i % 39 == 1 ? 0 : p.getY(), p.getZ() + 5e6);
        if (i % 78 == 1) v = new Vector3D(0, 0, v.getZ());
        Vector3D pull = new Vector3D(-mu / (radius * radius * radius), p), push = new Vector3D(r.nextDouble() * 1e-3, new Vector3D(r.nextDouble() * 6, r.nextDouble()));
        return new PVCoordinates(p, v, accelerated ? i % 22 == 0 || i % 26 == 1 ? pull : pull.add(push) : Vector3D.ZERO);
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 2000;
        long failures = 0;
        List<LOFType> frames = new ArrayList<>(Arrays.asList(LOFType.values()));
        frames.add(null);
        for (boolean accelerated : new boolean[] {false, true}) {
            SplittableRandom r = new SplittableRandom(accelerated ? 3 : 4);
            PVCoordinates[] states = new PVCoordinates[n];
            for (int i = 0; i < n; i++) states[i] = state(r, i, accelerated);
            try (Arena arena = Arena.ofShared()) {
                MemorySegment in = arena.allocate(JAVA_DOUBLE, 9L * n), out = arena.allocate(JAVA_DOUBLE, (long) RustEarthFrames.SIZE * n);
                for (int i = 0; i < n; i++) {
                    Vector3D[] s = {states[i].getPosition(), states[i].getVelocity(), states[i].getAcceleration()};
                    for (int j = 0; j < 9; j++) in.setAtIndex(JAVA_DOUBLE, 9L * i + j, s[j / 3].toArray()[j % 3]);
                }
                for (LOFType from : frames) for (LOFType to : frames) {
                    // each frame against the inertial one both ways, then each against a few others
                    if (from == to && from != LOFType.VNC || from != null && to != null && (from.ordinal() + to.ordinal()) % 4 != 0) continue;
                    RustEarthFrames.local(from, to, n, in, out);
                    AbsoluteDate d = AbsoluteDate.J2000_EPOCH;
                    failures += EarthFramesParity.compare((accelerated ? "with" : "no") + " acceleration: " + (from == null ? "inertial" : from) + " to " + (to == null ? "inertial" : to), n, out,
                        i -> from == null ? to.transformFromInertial(d, states[i]) : to == null ? from.transformToInertial(d, states[i]) : to.transformFromLOF(from, d, states[i]),
                        i -> states[i].toString());
                }
            }
        }
        System.out.println(failures == 0 ? "ALL IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
