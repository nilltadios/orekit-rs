package org.orekit.rust;

import static java.lang.foreign.ValueLayout.*;
import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.errors.*;
import org.orekit.frames.FramesFactory;
import org.orekit.orbits.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares how measurements move a satellite whose elements change by other forces too: with derivatives, from a Cartesian orbit, and twice. Much of it is lost in the last digits of a measurement, thus this looks at
 * position and velocity themselves, bit for bit.
 */
public final class ForcedShiftParity {
    private static final MethodHandle AFTER = Native.bind("orekit_rs_after_steps", FunctionDescriptor.of(JAVA_INT, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS));

    /** Position, velocity, acceleration, and two steps with their derivatives. */
    static double[] random(SplittableRandom r, int i, double mu) {
        double e = i % 10 == 0 ? 0 : 0.8 * Math.pow(r.nextDouble(), 3), a = 6.6e6 * Math.pow(7, r.nextDouble()) / (1 - e);
        double inclination = i % 10 == 1 ? 0 : 3 * r.nextDouble();
        var pv = new KeplerianOrbit(a, e, inclination, 6 * r.nextDouble(), 6 * r.nextDouble(), 6 * r.nextDouble(), PositionAngleType.TRUE, FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, mu).getPVCoordinates();
        Vector3D p = pv.getPosition(), v = pv.getVelocity();
        // other forces from too weak to count to a strong engine, sometimes in the plane of the equator with the orbit
        double other = i % 10 == 2 ? 0 : Math.pow(10, 10 * r.nextDouble() - 10);
        Vector3D f = new Vector3D(-mu / (p.getNorm2Sq() * p.getNorm()), p).add(new Vector3D(other, new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, i % 20 == 1 ? 0 : r.nextDouble() - 0.5)));
        double[] x = new double[23];
        System.arraycopy(p.toArray(), 0, x, 0, 3);
        System.arraycopy(v.toArray(), 0, x, 3, 3);
        System.arraycopy(f.toArray(), 0, x, 6, 3);
        for (int k = 0; k < 2; k++) {
            int kind = r.nextInt(6);
            // the time of a signal, clocks that are minutes off, hours, or none; sometimes only derivatives, or none of them
            x[9 + 7 * k] = kind < 2 ? 0 : (r.nextDouble() - 0.5) * (kind < 4 ? 0.3 : kind == 4 ? 600 : 20000);
            if (kind != 1 && kind != 3) for (int j = 0; j < 6; j++) x[10 + 7 * k + j] = (r.nextDouble() - 0.5) * (j < 3 ? 1e-8 : 1e-5);
        }
        return x;
    }

    static double[] orekit(double[] x, double mu) {
        var date = new FieldAbsoluteDate<>(GradientField.getField(6), AbsoluteDate.J2000_EPOCH);
        var p = new FieldVector3D<>(Gradient.variable(6, 0, x[0]), Gradient.variable(6, 1, x[1]), Gradient.variable(6, 2, x[2]));
        var v = new FieldVector3D<>(Gradient.variable(6, 3, x[3]), Gradient.variable(6, 4, x[4]), Gradient.variable(6, 5, x[5]));
        var a = new FieldVector3D<>(GradientField.getField(6), new Vector3D(x[6], x[7], x[8]));
        try {
            FieldOrbit<Gradient> orbit = OrbitParamsType.EQUINOCTIAL.convertType(new FieldCartesianOrbit<>(new TimeStampedFieldPVCoordinates<>(date, p, v, a), FramesFactory.getGCRF(), Gradient.constant(6, mu)));
            for (int k = 9; k < 23; k += 7) orbit = orbit.shiftedBy(new Gradient(x[k], Arrays.copyOfRange(x, k + 1, k + 7)));
            var there = orbit.getPVCoordinates();
            var q = there.getPosition();
            var w = there.getVelocity();
            return Stream.of(q.getX(), q.getY(), q.getZ(), w.getX(), w.getY(), w.getZ()).flatMapToDouble(g -> DoubleStream.concat(DoubleStream.of(g.getValue()), Arrays.stream(g.getGradient()))).toArray();
        } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException e) {
            double[] none = new double[42];
            Arrays.fill(none, Double.NaN);
            return none;
        }
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 200_000;
        double mu = Constants.EIGEN5C_EARTH_MU;
        Setup.orekitData();
        double[][] cases = IntStream.range(0, n).parallel().mapToObj(i -> random(new SplittableRandom(1_000_003L * i), i, mu)).toArray(double[][]::new);
        double[][] java = Arrays.stream(cases).parallel().map(x -> orekit(x, mu)).toArray(double[][]::new);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment in = arena.allocate(8L * 23 * n), out = arena.allocate(8L * 42 * n);
            for (int i = 0; i < n; i++) MemorySegment.copy(cases[i], 0, in, JAVA_DOUBLE, 8L * 23 * i, 23);
            if ((int) AFTER.invokeExact(mu, (long) n, in, out) != 0) throw new IllegalStateException();
            long bad = 0, none = 0;
            for (int i = 0; i < n; i++) {
                if (Double.isNaN(java[i][0])) none++;
                for (int j = 0; j < 42; j++) {
                    double rust = out.getAtIndex(JAVA_DOUBLE, 42L * i + j);
                    if (!MathParity.same(java[i][j], rust) && bad++ < 5) System.out.printf("  case %d %s, value %d: Orekit %s, Rust %s%n", i, Arrays.toString(cases[i]), j, java[i][j], rust);
                }
            }
            System.out.printf("%s satellites moved twice by elements with rates, with derivatives: %,d values, %,d differ (Orekit throws for %d of %d)%n", bad == 0 ? "PASS" : "FAIL", 42L * n, bad, none, n);
            System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " VALUES DIFFER");
            System.exit(bad == 0 ? 0 : 1);
        }
    }
}
