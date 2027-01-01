package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.LocalizedCoreFormats;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.errors.OrekitException;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.propagation.*;
import org.orekit.rust.PropagatorParity.Script;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.PVCoordinates;

/**
 * Compares the numbers that propagators compute for each state with Orekit, bit for bit: several at once, some of which need others, wait until a date, never get their turn or fail, under names that
 * the initial state may use too, and changes of the state itself; with handlers of steps, detectors of events, resets and the ways left behind. Arguments and -Dcase as for {@link PropagatorParity}.
 */
public final class PropagatorDataParity {
    static final String ENOUGH = "enough of these numbers";
    private static final List<String> NAMES = List.of("a", "bc", "def", "x", "yz");

    private static List<Integer> code(String name) { return name.chars().boxed().toList(); }

    static void provide(Script s, AbsoluteDate at, double span) {
        SplittableRandom r = s.r;
        // Orekit's forces see states that are changed, and those of the port do not
        int what = r.nextInt(s.kind.integrates() ? 5 : 6), k = s.extras++;
        String name = what == 5 ? "" : NAMES.get(r.nextInt(NAMES.size())), need = NAMES.get(r.nextInt(NAMES.size()));
        double x = r.nextDouble(-20, 20);
        AbsoluteDate from = what == 3 && r.nextInt(3) > 0 ? at.shiftedBy(3 * span + 1) : at.shiftedBy(r.nextDouble(-1, 1) * span);
        s.order("computes " + (what == 5 ? "changes" : name + " by " + what + (what == 1 ? " from " + need : "")), 12, RustEvents.code(what, code(name), code(need), x, from), () -> {
            try { s.p.addAdditionalDataProvider(what == 5 ? change(x) : numbers(s, k, what, name, need, x, from)); s.log.mark(1); } catch (OrekitException e) { s.refused++; s.log.failed(e); }
            for (String n : s.p.getManagedAdditionalData()) n.chars().forEach(s.log::mark);
        });
    }

    static void withdraw(Script s) {
        String name = s.r.nextInt(4) == 0 ? "" : NAMES.get(s.r.nextInt(NAMES.size()));
        s.order("computes " + name + " no longer", 13, RustEvents.code(code(name)), () -> ((AbstractPropagator) s.p).removeAdditionalDataProvider(name));
    }

    private static AdditionalDataProvider<double[]> numbers(Script s, int k, int what, String name, String need, double x, AbsoluteDate from) {
        return new AdditionalDataProvider<>() {
            @Override public String getName() { return name; }
            @Override public void init(SpacecraftState initial, AbsoluteDate target) { if (k < s.quiet) return; s.log.mark(8000 + k); s.log.state(initial); s.log.date(target); }
            @Override public boolean yields(SpacecraftState y) { return what == 1 ? !y.hasAdditionalData(need) : what == 4 && y.getDate().isBeforeOrEqualTo(from); }
            @Override public double[] getAdditionalData(SpacecraftState y) {
                return switch (what) {
                    // getPosition alone may be computed in another way
                    case 0 -> new double[] {y.getPVCoordinates().getPosition().getNorm(), y.getMass()};
                    case 1 -> DoubleStream.of(y.getAdditionalState(need)).map(v -> v * 2).toArray();
                    case 2 -> RustGuidance.numbers(y.getAttitude().withReferenceFrame(y.getFrame()).getOrientation());
                    case 3 -> { if (y.getDate().isAfter(from)) throw new OrekitException(LocalizedCoreFormats.SIMPLE_MESSAGE, ENOUGH); yield new double[] {x}; }
                    default -> new double[] {y.getVelocity().getNorm()};
                };
            }
        };
    }

    private static AbstractStateModifier change(double x) {
        return new AbstractStateModifier() {
            @Override public SpacecraftState change(SpacecraftState y) {
                var moved = new PVCoordinates(y.getPVCoordinates().getPosition(), y.getVelocity().add(new Vector3D(x, 0, 0)));
                return new SpacecraftState(new CartesianOrbit(moved, y.getFrame(), y.getDate(), y.getOrbit().getMu()), y.getAttitude(), y.getMass() * 0.9, y.getAdditionalDataValues(), y.getAdditionalStatesDerivatives()).withMassRate(y.getMassRate());
            }
        };
    }

    public static void main(String[] args) throws Exception { PropagatorParity.compare(args, PropagatorParity.Focus.DATA); }
}
