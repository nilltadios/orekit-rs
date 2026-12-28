package org.orekit.rust;

import java.util.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.frames.Frame;
import org.orekit.orbits.*;
import org.orekit.propagation.analytical.KeplerianPropagator;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/**
 * Compares the factories of orbits with Orekit's: from an orbit to six parameters and back, for all elements and angles, with changes of every property of the parameters, new orbits in other frames, derivatives and
 * copies. All numbers, the names and which calls fail are compared. Arguments: how many cases.
 */
public final class OrbitFactoryParity {
    static final double MU = PropagatorParity.MU;

    private OrbitFactoryParity() { }

    /** Orbits of all shapes, also those that some elements cannot describe. */
    enum Shape { USUAL, CIRCULAR, EQUATORIAL, BACKWARD, NARROW, OPEN, FALLING, NOT_NUMBERS }

    /** An orbit of a kind and how Rust makes it. */
    static Made orbit(SplittableRandom r, OrbitParamsType type, Shape shape, Frame frame, AbsoluteDate date) {
        double mu = r.nextInt(3) == 0 ? MU * r.nextDouble(0.5, 2) : MU;
        if (shape == Shape.FALLING || shape == Shape.NOT_NUMBERS) {
            Vector3D p = PropagatorParity.vector(r, 1e7), v = shape == Shape.FALLING ? p.scalarMultiply(r.nextInt(3) == 0 ? 0 : 1e-4) : new Vector3D(Double.NaN, 1, 2);
            var pv = new TimeStampedPVCoordinates(date, p, v);
            return new Made(RustEvents.code(0, -1, mu, 2, p, v, Vector3D.ZERO), new CartesianOrbit(pv, frame, mu));
        }
        double a = r.nextDouble(6.5e6, 5e7), e = shape == Shape.CIRCULAR ? r.nextInt(2) * 1e-9 * r.nextDouble() : shape == Shape.NARROW ? r.nextDouble(0.9, 0.999) : shape == Shape.OPEN ? r.nextDouble(1.01, 3) : r.nextDouble(0, 0.7);
        double i = shape == Shape.EQUATORIAL ? r.nextInt(2) * 1e-9 : shape == Shape.BACKWARD ? Math.PI - r.nextInt(2) * 1e-6 : r.nextDouble(0.01, 3.1);
        var o = new KeplerianOrbit(shape == Shape.OPEN ? -a : a, e, i, r.nextDouble(-7, 7), r.nextDouble(-7, 7), r.nextDouble(-1, 1) * (shape == Shape.OPEN ? 1 : 7), PositionAngleType.MEAN, frame, date, mu);
        return PropagatorParity.made(r, o, type, r.nextInt(3) == 0);
    }

    static AbstractOrbitFactory<?> factory(Orbit o, double position, PositionAngleType angle) {
        return switch (o) {
            case CartesianOrbit c -> new CartesianOrbitFactory(c, position); case KeplerianOrbit k -> new KeplerianOrbitFactory(k, position, angle);
            case CircularOrbit c -> new CircularOrbitFactory(c, position, angle); case EquinoctialOrbit e -> new EquinoctialOrbitFactory(e, position, angle);
            default -> throw new IllegalStateException();
        };
    }

    static void write(Log log, Orbit o, PositionAngleType angle) {
        double[] values = new double[6];
        o.getType().mapOrbitToArray(o, angle, values, null);
        log.mark(PropagatorParity.SETS.indexOf(o.getType()));
        log.numbers(values); log.numbers(o.getMu());
        log.vectors(o.getPosition(), o.getVelocity());
    }

    /** A new value of property `what` of a parameter. */
    static double value(SplittableRandom r, ParameterDriver d, int what) {
        double near = d.getValue() + d.getScale() * r.nextDouble(-3, 3);
        return switch (what) {
            case 0 -> switch (r.nextInt(8)) { case 0 -> -near; case 1 -> 1e3 * near; case 2 -> 0; case 3 -> r.nextInt(4) == 0 ? Double.NaN : near; default -> near; };
            case 1 -> r.nextInt(6) == 0 ? 1e6 * r.nextDouble(-1, 1) : r.nextDouble(-3, 3);
            case 2, 5, 6 -> r.nextInt(5) == 0 ? -near : near;
            case 3 -> r.nextInt(8) == 0 ? 0 : d.getScale() * r.nextDouble(-2, 2);
            default -> r.nextInt(2);
        };
    }

    static String one(World w, Script s, SplittableRandom r, int i) {
        OrbitParamsType type = PropagatorParity.SETS.get(i % 4);
        Shape shape = Shape.values()[r.nextInt(3) == 0 ? r.nextInt(Shape.values().length) : 0];
        PositionAngleType angle = PropagatorParity.ANGLES.get(i / 4 % 3);
        int f = r.nextInt(3);
        Frame frame = w.frames().get(f);
        AbsoluteDate date = ForceParity.DATE.shiftedBy(1e5 * r.nextDouble());
        Made start = orbit(r, type, shape, frame, date);
        double position = r.nextInt(40) == 0 ? 0 : Math.pow(10, r.nextDouble(-3, 4));
        AbstractOrbitFactory<?>[] made = {null};
        s.add("factory of " + start.orbit() + " in " + f + " with " + position, RustEvents.code(0, start.code(), PropagatorParity.ANGLES.indexOf(angle), f, date, position), () -> s.attempt(-1, () -> {
            made[0] = factory(start.orbit(), position, angle);
            s.p = new KeplerianPropagator(new KeplerianOrbit(7e6, 0, 0, 0, 0, 0, PositionAngleType.MEAN, frame, date, MU));
        }));
        tell(s, made);
        for (int k = r.nextInt(2, 14); k > 0; k--) act(w, s, r, made);
        return type + (type == OrbitParamsType.CARTESIAN ? "" : " " + angle) + " " + shape;
    }

    static void tell(Script s, AbstractOrbitFactory<?>[] made) { s.order("parameters", 0, new long[0], () -> made[0].getOrbitalParametersDrivers().getDrivers().forEach(d -> Builders.driver(s.log, d))); }

    static void act(World w, Script s, SplittableRandom r, AbstractOrbitFactory<?>[] made) {
        int what = r.nextInt(16);
        switch (what) {
            case 0, 1, 2, 3, 4 -> {
                int k = r.nextInt(6), property = what < 3 ? 1 : r.nextInt(7);
                // the numbers depend on what is there when Orekit comes to it
                long[] code = RustEvents.code(1, k, property, 0.0);
                long own = r.nextLong();
                s.add("change " + property + " of parameter " + k, code, () -> { s.log.mark(1001); s.attempt(1, () -> {
                    ParameterDriver d = made[0].getOrbitalParametersDrivers().getDrivers().get(k);
                    double x = value(new SplittableRandom(own), d, property);
                    code[3] = Double.doubleToRawLongBits(x);
                    Builders.change(d, property, x);
                    s.log.mark(1);
                }); });
                tell(s, made);
            }
            case 5, 6, 7 -> s.order("orbit", 2, new long[0], () -> { Orbit o = made[0].createFromDrivers(); o.getPVCoordinates(); s.log.mark(1); s.log.date(o.getDate()); write(s.log, o, made[0].getPositionAngleType()); });
            case 8 -> {
                int f = r.nextInt(3);
                AbsoluteDate date = ForceParity.DATE.shiftedBy(1e5 * r.nextDouble());
                Made other = orbit(r, PropagatorParity.SETS.get(r.nextInt(4)), Shape.values()[r.nextInt(3) == 0 ? r.nextInt(Shape.values().length) : 0], w.frames().get(f), date);
                s.order("reset to " + other.orbit() + " in " + f, 3, RustEvents.code(other.code(), f, date), () -> { made[0].reset(other.orbit()); s.log.mark(1); });
                tell(s, made);
            }
            case 9 -> s.order("derivatives by elements", 4, new long[0], () -> { var m = made[0].getJacobianWrtParameters(); s.log.mark(1); for (double[] row : m.getData()) s.log.numbers(row); });
            case 10 -> s.order("derivatives by coordinates", 5, new long[0], () -> { var m = made[0].getJacobianWrtCartesian(); s.log.mark(1); for (double[] row : m.getData()) s.log.numbers(row); });
            case 11 -> { s.order("copy", 6, new long[0], () -> { made[0] = (AbstractOrbitFactory<?>) made[0].clone(); s.log.mark(1); }); tell(s, made); }
            case 12 -> { int angle = r.nextInt(3); s.order("angle " + angle, 7, RustEvents.code(angle), () -> made[0].setPositionAngleType(PropagatorParity.ANGLES.get(angle))); }
            case 13 -> { double mu = MU * r.nextDouble(0.5, 2); s.order("mu " + mu, 8, RustEvents.code(mu), () -> made[0].setMu(mu)); }
            case 14 -> { AbsoluteDate date = ForceParity.DATE.shiftedBy(1e5 * r.nextDouble()); s.order("date " + date, 9, RustEvents.code(date), () -> made[0].setDate(date)); }
            default -> { int f = r.nextInt(3); s.order("frame " + f, 10, RustEvents.code(f), () -> made[0].setFrame(w.frames().get(f))); }
        }
    }

    public static void main(String[] args) throws Exception {
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 60_000;
        Builders.world(w -> Builders.compare(w, "orbit factories", cases, 160_000_000L, OrbitFactoryParity::one));
    }
}
