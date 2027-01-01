package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.Rotation;
import org.hipparchus.linear.*;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.forces.ForceModel;
import org.orekit.frames.LOFType;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.propagation.analytical.gnss.GNSSPropagator;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.propagation.semianalytical.dsst.*;
import org.orekit.rust.PropagatorParity.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

/**
 * Compares state transition matrices and columns for parameters behind the interface of all propagators with Orekit, bit for bit: with any name, first matrix and first columns, read by harvesters from the states of
 * propagations, handlers, detectors and of the ways left behind, together with other numbers, new states that have the matrices or not, and several harvesters at once. Arguments and -Dcase as for
 * {@link PropagatorParity}.
 */
public final class PropagatorMatricesParity {
    /** A parameter that both sides know: whose numbers it goes by in Rust, and its number there. */
    record Known(int by, int code) { }

    /** What Orekit derives by a law that the forces of the port know too. */
    static GuidanceParity.Both law(SplittableRandom r) {
        switch (r.nextInt(5)) {
            case 0: { Rotation q = AttitudeParity.rotation(r); return GuidanceParity.of("fixed", RustAttitudes.Law.fixed(q), new FrameAlignedProvider(q, ForceParity.GCRF)); }
            case 1: return GuidanceParity.of("nadir", RustAttitudes.Law.towards(RustAttitudes.Target.NADIR), new NadirPointing(ForceParity.GCRF, ForceParity.earth));
            case 2: return GuidanceParity.of("centre", RustAttitudes.Law.towards(RustAttitudes.Target.CENTRE), new BodyCenterPointing(ForceParity.GCRF, ForceParity.earth));
            default: {
                LOFType type = LOFType.values()[r.nextInt(LOFType.values().length)];
                LofOffset local = ManeuverParity.local(type, r);
                return GuidanceParity.of("local " + type, RustAttitudes.Law.local(type, local.getOffset()), local);
            }
        }
    }

    /** The drivers of a propagator. */
    private static List<ParameterDriver> drivers(Propagator p) {
        return switch (p) {
            case NumericalPropagator n -> n.getAllForceModels().stream().flatMap(f -> f.getParametersDrivers().stream()).toList();
            case DSSTPropagator d -> d.getAllForceModels().stream().flatMap(f -> f.getParametersDrivers().stream()).toList();
            case GNSSPropagator<?> g -> g.getParametersDrivers();
            case ParameterDriversProvider d -> d.getParametersDrivers();
            default -> List.of();
        };
    }

    /** The parameters that a new propagator can be asked for. */
    private static Map<String, Known> known(Script s) {
        Map<String, Known> all = new TreeMap<>(s.parameters);
        switch (s.kind) {
            case BROUWER_LYDDANE -> all.put(BrouwerLyddanePropagator.M2_NAME, new Known(2, 0));
            case TLE -> all.put("BSTAR", new Known(2, 0));
            case NAVIGATION -> { for (int k = 0; k < s.orbital.size(); k++) all.put(s.orbital.get(k), new Known(2, k)); }
            default -> { }
        }
        return all;
    }

    /** What comes next; everything ends with a look at the matrices. */
    static int next(Script s, int k) {
        if (k == 0) return 24;
        SplittableRandom r = s.r;
        // Orekit cannot give a navigation satellite with chosen parameters another state (finding F268)
        boolean open = s.kind != Kind.NAVIGATION || s.columns.isEmpty();
        if (r.nextInt(3) == 0) return 25;
        int what = List.of(24, 23, 20, 0, 0, 0, 4, 6, 8, 13, 13, 16, 18, 19, 19, 26).get(r.nextInt(16));
        // Orekit makes its model anew for each state that a detector looks at
        if (!s.kind.integrates() && what == 19 && r.nextInt(3) > 0) what = 0;
        return !s.kind.integrates() && (what == 23 || what == 26) || !open && (what == 8 || what == 19) ? 0 : what;
    }

    private static double[] numbers(SplittableRandom r, int n) { return r.doubles(n, -2, 2).toArray(); }

    /** Asks for matrices, and for the same columns each time. */
    static void ask(Script s) {
        SplittableRandom r = s.r;
        String name = r.nextInt(6) == 0 ? List.of("a", "bc").get(r.nextInt(2)) : r.nextInt(4) == 0 ? "other" : "stm";
        if (s.columns == null) {
            Map<String, Known> all = known(s);
            List<String> names = new ArrayList<>(all.keySet());
            Collections.shuffle(names, new Random(r.nextInt()));
            s.columns = new LinkedHashMap<>();
            names.stream().limit(r.nextInt(3) == 0 ? 0 : r.nextInt(1, 7)).forEach(n -> s.columns.put(n, all.get(n)));
        }
        double[] first = r.nextInt(3) > 0 ? null : numbers(r, 36);
        List<Object> code = new ArrayList<>(List.of(code(name), first != null));
        if (first != null) code.add(first);
        code.add(s.columns.size());
        var begin = new DoubleArrayDictionary();
        s.columns.forEach((n, k) -> {
            double[] x = r.nextInt(3) > 0 ? null : numbers(r, 6);
            code.addAll(List.of(code(n), k.by, k.code, x != null));
            if (x != null) { code.add(x); begin.put(n, x); }
        });
        s.order("matrices " + name + (first == null ? "" : " from another one") + " by " + s.columns.keySet(), 15, RustEvents.code(code.toArray()), () -> {
            for (ParameterDriver d : drivers(s.p)) d.setSelected(s.columns.containsKey(d.getName()));
            MatricesHarvester h;
            RealMatrix start = first == null ? null : MatrixUtils.createRealMatrix(IntStream.range(0, 6).mapToObj(i -> Arrays.copyOfRange(first, 6 * i, 6 * i + 6)).toArray(double[][]::new));
            // tables give none, others say so
            try { h = s.p.setupMatricesComputation(name, start, begin); } catch (UnsupportedOperationException e) { h = null; }
            if (h == null) { s.refused++; s.log.mark(-1); return; }
            s.log.mark(1);
            for (String n : h.getJacobiansColumnsNames()) n.chars().forEach(s.log::mark);
            s.harvesters.add(h);
            if (s.p instanceof DSSTPropagator d && d.getPropagationType() == PropagationType.OSCULATING) s.osculating.add(h);
        });
        s.matrices.put(name, 36);
        s.columns.keySet().forEach(n -> s.matrices.put(n, 6));
        read(s);
    }

    private static List<Integer> code(String name) { return name.chars().boxed().toList(); }

    /** Whether something is done; what fails counts as such. */
    private static void attempt(Script s, Runnable run) {
        try { run.run(); s.log.mark(1); } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException | NullPointerException e) { if (EventParity.ONE >= 0) e.printStackTrace(System.out); s.stopped |= s.unseen(e); s.log.failed(e); }
    }

    /** What all harvesters say of the latest state. */
    static void read(Script s) {
        int how = s.r.nextInt(3);
        s.order("harvest " + how, 16, RustEvents.code(how), () -> {
            SpacecraftState x = s.latest;
            if (x == null) return;
            for (MatricesHarvester h : s.harvesters) {
                // for mean states, which have no use for them, Orekit lacks part of the terms and fails
                if (how > 1) attempt(s, () -> { if (s.osculating.contains(h) && h instanceof DSSTHarvester d) { d.initializeFieldShortPeriodTerms(x); d.updateFieldShortPeriodTerms(x); } });
                if (how > 0) attempt(s, () -> h.setReferenceState(x));
                // Orekit has no numbers for these states, or none yet
                RealMatrix m = null, c = null;
                int[] found = {0, 0};
                try { m = h.getStateTransitionMatrix(x); } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException | NullPointerException | ArrayIndexOutOfBoundsException e) { found[0] = -1; }
                try { c = h.getParametersJacobian(x); } catch (OrekitException | OrekitIllegalArgumentException | MathRuntimeException | NullPointerException | ArrayIndexOutOfBoundsException e) { found[1] = -1; }
                if (m == null) s.log.mark(found[0]); else { s.log.mark(1); s.harvested++; for (double[] row : m.getData()) s.log.numbers(row); }
                if (c == null) s.log.mark(found[1]); else { s.log.mark(c.getColumnDimension()); for (int k = 0; k < c.getColumnDimension(); k++) s.log.numbers(c.getColumn(k)); }
            }
        });
    }

    /** The parameters of forces, as those that compare them alone name them. */
    static void name(Script s, ForcePartialsParity.Names names, int by) {
        names.ids.forEach((name, id) -> { if (!names.unlike.contains(name)) s.parameters.put(name, new Known(by, id.id())); });
    }

    public static void main(String[] args) throws Exception { PropagatorParity.compare(args, PropagatorParity.Focus.MATRICES); }
}
