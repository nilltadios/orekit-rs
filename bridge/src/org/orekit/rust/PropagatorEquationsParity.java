package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.LocalizedCoreFormats;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.errors.OrekitException;
import org.orekit.propagation.*;
import org.orekit.propagation.integration.*;
import org.orekit.rust.PropagatorParity.Script;
import org.orekit.time.AbsoluteDate;

/**
 * Compares numbers that are integrated beside the motion with Orekit, bit for bit: several equations at once, some of which wait for the rates or numbers of others, add something to the rates of the motion,
 * fail, or have rates of the wrong length, for numerical propagation, motion without a central body, mean elements and GLONASS messages; together with numbers that are computed, handlers of steps, detectors of
 * events, new states that have these numbers or not, and the ways left behind, also where equations came after the propagation. Arguments and -Dcase as for {@link PropagatorParity}.
 */
public final class PropagatorEquationsParity {
    private static final List<String> NAMES = List.of("a", "bc", "def", "x", "yz");
    private static final double[] MOTION = {1e-3, 1e-9, -1e-9, 1e-9, 1e-9, -1e-9, 1e-3};

    private static List<Integer> code(String name) { return name.chars().boxed().toList(); }

    /** Up to three more equations. */
    static void integrate(Script s, AbsoluteDate at, double span) {
        SplittableRandom r = s.r;
        for (int n = r.nextInt(1, 4); n > 0; n--) {
            int k = s.extras++, what = r.nextInt(12) == 0 ? r.nextInt(7, 10) : r.nextInt(8) == 0 ? 3 : List.of(0, 1, 2, 4, 5, 6).get(r.nextInt(6));
            int some = r.nextInt(10) == 0 ? r.nextInt(10, 90) : r.nextInt(1, 6);
            // the port has room for 240, also with five more of each name
            int count = some > 5 && some + s.beside.values().stream().mapToInt(x -> x).sum() > 220 ? 5 : some;
            String name = NAMES.get(r.nextInt(NAMES.size())), need = NAMES.get(r.nextInt(NAMES.size()));
            double x = r.nextDouble(-1e-3, 1e-3);
            AbsoluteDate from = what == 3 && r.nextInt(3) > 0 ? at.shiftedBy(3 * span + 1) : at.shiftedBy(r.nextDouble(-1, 1) * span);
            s.order("integrates " + count + " " + name + " by " + what + (what == 2 || what == 4 ? " from " + need : ""), 14, RustEvents.code(what, code(name), code(need), count, x, from), () -> {
                if (s.p instanceof AbstractIntegratedPropagator a) {
                    try { a.addAdditionalDerivativesProvider(equations(s, k, what, name, need, count, x, from)); s.log.mark(1); } catch (OrekitException e) { s.refused++; s.log.failed(e); }
                } else s.log.mark(-1);
                for (String m : s.p.getManagedAdditionalData()) m.chars().forEach(s.log::mark);
            });
            // the first of a name counts, and if something is computed under it the numbers do no harm
            s.beside.putIfAbsent(name, count);
        }
    }

    /** Whether Java found fewer numbers in an array than there should be, where the port says so. */
    static boolean short_(RuntimeException e) {
        // an integration without any of them has not even an empty array
        if (e instanceof NullPointerException) return e.getStackTrace()[0].getClassName().endsWith(".ODEState");
        return e instanceof ArrayIndexOutOfBoundsException && Arrays.stream(e.getStackTrace()).limit(4).anyMatch(t -> t.getClassName().startsWith("org.orekit.propagation.integration.") || t.getClassName().endsWith(".ODEState") || t.getMethodName().equals("shiftAdditional"));
    }

    private static AdditionalDerivativesProvider equations(Script s, int k, int what, String name, String need, int count, double x, AbsoluteDate from) {
        return new AdditionalDerivativesProvider() {
            @Override public String getName() { return name; }
            @Override public int getDimension() { return count; }
            @Override public void init(SpacecraftState initial, AbsoluteDate target) { s.log.mark(9000 + k); s.log.state(initial); s.log.date(target); }
            @Override public boolean yields(SpacecraftState y) {
                return switch (what) { case 2 -> !y.hasAdditionalStateDerivative(need); case 4 -> !y.hasAdditionalData(need); case 6 -> y.getDate().isBeforeOrEqualTo(from); default -> false; };
            }
            private double[] some(double... all) { return IntStream.range(0, count).mapToDouble(i -> x * (i < all.length ? all[i] : i)).toArray(); }
            private double[] own(SpacecraftState y) { return some(y.getAdditionalState(name)); }
            private double[] same(int n) { double[] all = new double[n]; Arrays.fill(all, x); return all; }
            @Override public CombinedDerivatives combinedDerivatives(SpacecraftState y) {
                double[] rates = switch (what) {
                    case 0 -> {
                        var pv = y.getPVCoordinates();
                        Vector3D p = pv.getPosition();
                        yield some(p.getNorm(), y.getMass(), pv.getVelocity().getX(), pv.getAcceleration().getZ(), y.getMassRate());
                    }
                    case 1 -> own(y);
                    case 2 -> some(y.getAdditionalStateDerivative(need));
                    case 3 -> { if (y.getDate().isAfter(from)) throw new OrekitException(LocalizedCoreFormats.SIMPLE_MESSAGE, PropagatorDataParity.ENOUGH); yield own(y); }
                    case 4 -> some(y.getAdditionalState(need));
                    case 5, 6 -> some(RustGuidance.numbers(y.getAttitude().withReferenceFrame(y.getFrame()).getOrientation()));
                    case 7 -> same(count + 1);
                    case 8 -> same(count - 1);
                    default -> same(count);
                };
                return new CombinedDerivatives(rates, switch (what) { case 5, 6 -> Arrays.stream(MOTION).limit(k % 8).map(size -> x * size).toArray(); case 9 -> new double[8]; default -> null; });
            }
        };
    }

    public static void main(String[] args) throws Exception { PropagatorParity.compare(args, PropagatorParity.Focus.EQUATIONS); }
}
