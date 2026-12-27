package org.orekit.rust;

import java.util.*;
import java.util.concurrent.ConcurrentSkipListMap;
import java.util.concurrent.atomic.AtomicLong;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.ode.*;
import org.hipparchus.ode.nonstiff.*;
import org.orekit.attitudes.*;
import org.orekit.forces.gravity.NewtonianAttraction;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.conversion.*;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/**
 * Compares all integrators with Hipparchus' and Orekit's: first those that come out of Orekit's builders, with the tolerances behind them and a propagation with each, then all that propagators can do, with any
 * integrator behind them: forces, events, handlers, resets, and the way kept. Arguments: what to compare (builders, or calls, steps, events or data of propagators), how many cases (of each kind of propagator), and
 * a number for other random cases.
 */
public final class IntegratorParity {
    private IntegratorParity() { }

    enum Name { EULER, MIDPOINT, CLASSICAL, GILL, THREE_EIGHTHS, LUTHER, HIGHAM_HALL_54, DORMAND_PRINCE_54, DORMAND_PRINCE_853, GRAGG_BULIRSCH_STOER, ADAMS_BASHFORTH, ADAMS_MOULTON;
        boolean even() { return ordinal() <= LUTHER.ordinal(); }
        boolean remembers() { return ordinal() >= ADAMS_BASHFORTH.ordinal(); }
    }

    /** How often each method was at work in the propagators. */
    static final Map<String, AtomicLong> DRAWN = new ConcurrentSkipListMap<>();

    /** A method, how many steps it remembers, and the length of its steps, if they are all the same. */
    record Method(Name name, int remembered, double step) {
        static Method draw(SplittableRandom r, Kind kind) {
            Name name = Name.values()[r.nextInt(Name.values().length)];
            // a revolution around the Earth has some 6000 s, mean elements change slowly, and elsewhere the ways are long
            double length = switch (kind) { case MEAN -> r.nextDouble(3600, 90000); case FREE -> r.nextDouble(200, 5000); default -> r.nextDouble(5, 200); };
            Method m = new Method(name, r.nextInt(2, 9), r.nextInt(10) == 0 ? -length : length);
            DRAWN.computeIfAbsent(kind + " " + name, k -> new AtomicLong()).incrementAndGet();
            return m;
        }

        /** What Rust reads before the numbers of a propagator. */
        long[] code() { return RustEvents.code(14, name, remembered, step); }

        ODEIntegrator integrator(double min, double max, double[][] tol) {
            return switch (name) {
                case EULER -> new EulerIntegrator(step); case MIDPOINT -> new MidpointIntegrator(step); case CLASSICAL -> new ClassicalRungeKuttaIntegrator(step);
                case GILL -> new GillIntegrator(step); case THREE_EIGHTHS -> new ThreeEighthesIntegrator(step); case LUTHER -> new LutherIntegrator(step);
                case HIGHAM_HALL_54 -> new HighamHall54Integrator(min, max, tol[0], tol[1]);
                case DORMAND_PRINCE_54 -> new DormandPrince54Integrator(min, max, tol[0], tol[1]);
                case DORMAND_PRINCE_853 -> new DormandPrince853Integrator(min, max, tol[0], tol[1]);
                case GRAGG_BULIRSCH_STOER -> new GraggBulirschStoerIntegrator(min, max, tol[0], tol[1]);
                case ADAMS_BASHFORTH -> new AdamsBashforthIntegrator(remembered, min, max, tol[0], tol[1]);
                case ADAMS_MOULTON -> new AdamsMoultonIntegrator(remembered, min, max, tol[0], tol[1]);
            };
        }

        ODEIntegratorBuilder builder(double min, double max, ToleranceProvider errors) {
            return switch (name) {
                case EULER -> new EulerIntegratorBuilder(step); case MIDPOINT -> new MidpointIntegratorBuilder(step); case CLASSICAL -> new ClassicalRungeKuttaIntegratorBuilder(step);
                case GILL -> new GillIntegratorBuilder(step); case THREE_EIGHTHS -> new ThreeEighthesIntegratorBuilder(step); case LUTHER -> new LutherIntegratorBuilder(step);
                case HIGHAM_HALL_54 -> new HighamHall54IntegratorBuilder(min, max, errors);
                case DORMAND_PRINCE_54 -> new DormandPrince54IntegratorBuilder(min, max, errors);
                case DORMAND_PRINCE_853 -> new DormandPrince853IntegratorBuilder(min, max, errors);
                case GRAGG_BULIRSCH_STOER -> new GraggBulirschStoerIntegratorBuilder(min, max, errors);
                case ADAMS_BASHFORTH -> new AdamsBashforthIntegratorBuilder(remembered, min, max, errors);
                case ADAMS_MOULTON -> new AdamsMoultonIntegratorBuilder(remembered, min, max, errors);
            };
        }
    }

    /** A builder of both sides. */
    record Settings(Method method, double min, double max, int errors, double dp, double dv, double dm) {
        /** @param n the number of the case, by which the methods take turns */
        static Settings draw(SplittableRandom r, int n) {
            Name name = Name.values()[n % Name.values().length];
            // Orekit refuses methods that remember one step
            var method = new Method(name, r.nextInt(15) == 0 ? 1 : r.nextInt(6) == 0 ? r.nextInt(2, 31) : r.nextInt(2, 9), (r.nextInt(10) == 0 ? -1 : 1) * r.nextDouble(5, 200));
            double dp = Math.pow(10, r.nextDouble(-3, 2));
            return new Settings(method, (r.nextInt(8) == 0 ? -1 : 1) * Math.pow(10, r.nextDouble(-6, r.nextInt(6) == 0 ? 2 : -1)), r.nextInt(8) == 0 ? -300 : r.nextDouble(100, 2000), r.nextInt(3), dp, dp * 1e-3 * r.nextDouble(0.5, 2), Math.pow(10, r.nextDouble(-6, 0)));
        }
        ToleranceProvider tolerances() {
            return switch (errors) { case 0 -> ToleranceProvider.getDefaultToleranceProvider(dp); case 1 -> ToleranceProvider.of(CartesianToleranceProvider.of(dp)); default -> ToleranceProvider.of(CartesianToleranceProvider.of(dp, dv, dm)); };
        }
        ODEIntegratorBuilder builder() { return method.builder(min, max, tolerances()); }
        long[] code() { return RustEvents.code(method.name, method.remembered, method.step, min, max, dp, dv, dm, errors); }
        @Override public String toString() { return method + " from " + min + " to " + max + " s, errors " + errors + ": " + dp + ", " + dv + ", " + dm; }
    }

    static void tell(Log log, double[][] tol) { log.numbers(tol[0]); log.numbers(tol[1]); }

    /** Orekit's builder at work for an orbit or a motion. */
    static String builder(World w, Script s, SplittableRandom r, int i) {
        var settings = Settings.draw(r, i);
        var shapes = OrbitFactoryParity.Shape.values();
        var shape = r.nextInt(4) == 0 ? shapes[r.nextInt(shapes.length)] : shapes[0];
        AbsoluteDate at = ForceParity.DATE.shiftedBy(1e5 * r.nextDouble());
        Frame gcrf = w.frames().getFirst();
        Made start = OrbitFactoryParity.orbit(r, PropagatorParity.SETS.get(r.nextInt(4)), shape, gcrf, at);
        Orbit o = start.orbit();
        var errors = settings.tolerances();
        var builder = new ODEIntegratorBuilder[1];
        s.add("builder " + settings + " for " + o, RustEvents.code(1, start.code(), at, settings.code()), () -> s.attempt(-1, () -> {
            builder[0] = settings.builder();
            s.p = new org.orekit.propagation.analytical.KeplerianPropagator(new KeplerianOrbit(7e6, 0, 0, 0, 0, 0, PositionAngleType.MEAN, gcrf, at, PropagatorParity.MU));
            s.log.mark(1);
        }));
        String what = settings.method.name + (settings.method.name.remembers() ? " " + settings.method.remembered : "") + " " + shape;
        if (!settings.method.name.even()) {
            for (int k = r.nextInt(3); k > 0; k--) {
                int set = r.nextInt(4), angle = r.nextInt(3);
                s.order("tolerances for " + set + " " + angle, 0, RustEvents.code(set, angle), () -> { double[][] tol = errors.getTolerances(o, PropagatorParity.SETS.get(set), PropagatorParity.ANGLES.get(angle)); s.log.mark(1); tell(s.log, tol); });
            }
            if (r.nextInt(3) == 0) s.order("tolerances for a motion", 1, new long[0], () -> tell(s.log, errors.getTolerances(o.getPVCoordinates().getPosition(), o.getVelocity())));
        }
        double length = r.nextDouble(-8000, 8000);
        AbsoluteDate end = r.nextInt(20) == 0 ? at.shiftedBy(r.nextDouble(-20, 20)) : at.shiftedBy(length);
        int set = r.nextInt(4), angle = r.nextInt(3);
        GuidanceParity.Both law = GuidanceParity.plain(r, at, length, gcrf);
        // the attraction of the port's laws has no part in this
        var type = PropagatorParity.SETS.get(set);
        s.order("orbit in " + type + " " + angle + " to " + end, 2, RustEvents.code(set, angle, law.rust(), end), () -> {
            var p = new NumericalPropagator(builder[0].buildIntegrator(o, type, PropagatorParity.ANGLES.get(angle)), law.java());
            p.setOrbitParamsType(type);
            p.setPositionAngleType(PropagatorParity.ANGLES.get(angle));
            p.setInitialState(new SpacecraftState(o));
            p.setMu(o.getMu());
            var last = p.propagate(end);
            // elements that are numbers can have a position that is none, against the direction in the plane of the equator
            double[] elements = new double[6];
            type.mapOrbitToArray(last.getOrbit(), PropagatorParity.ANGLES.get(angle), elements, null);
            if (Arrays.stream(elements).anyMatch(Double::isNaN)) Script.numbers(Vector3D.NaN);
            s.log.mark(1);
            s.log.state(last);
        });
        int f = r.nextInt(5);
        s.order("motion in " + f + " to " + end, 3, RustEvents.code(f, law.rust(), end), () -> {
            var pv = new TimeStampedPVCoordinates(at, o.getPVCoordinates().getPosition(), o.getVelocity());
            var p = new NumericalPropagator(builder[0].buildIntegrator(new AbsolutePVCoordinates(w.frames().get(f), pv)), law.java());
            p.setOrbitParamsType(null);
            p.setIgnoreCentralAttraction(true);
            p.addForceModel(new NewtonianAttraction(o.getMu()));
            p.setInitialState(new SpacecraftState(new AbsolutePVCoordinates(gcrf, pv)));
            var last = p.propagate(end);
            Script.numbers(last.getPosition());
            s.log.mark(1);
            s.log.state(last);
        });
        return what;
    }

    public static void main(String[] args) throws Exception {
        String what = args.length > 0 ? args[0] : "builders";
        int cases = args.length > 1 ? Integer.parseInt(args[1]) : 0;
        long series = args.length > 2 ? Long.parseLong(args[2]) : 0;
        if (what.equals("builders")) { Builders.world(w -> Builders.compare(w, "builders of integrators", cases > 0 ? cases : 12000, 7_000_000 + 1_000_000_000L * series, IntegratorParity::builder)); return; }
        PropagatorParity.methods = true;
        PropagatorParity.told = DRAWN::toString;
        PropagatorParity.compare(new String[] {"" + (cases > 0 ? cases : 1500), "" + series, "NUMERICAL,MEAN,FREE"}, Focus.valueOf(what.toUpperCase(Locale.ROOT)));
    }
}
