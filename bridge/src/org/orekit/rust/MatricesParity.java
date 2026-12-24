package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.function.*;
import java.util.stream.IntStream;
import org.hipparchus.exception.*;
import org.hipparchus.linear.RealMatrix;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.errors.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.*;
import org.orekit.rust.RustMatrices.Theory;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares the state transition matrices of two-body motion, Brouwer-Lyddane and Eckstein-Hechler, and the derivatives by M2, with
 * those of Orekit's harvesters, bit for bit. */
public final class MatricesParity {
    static final int DATES = 11;
    static final RustMatrices.Field FIELD = new RustMatrices.Field(AnalyticalParity.RADIUS, AnalyticalParity.MU, AnalyticalParity.C);
    static int orbits = 1200;
    static long failures = 0;

    /** What a harvester answers for some dates, one after the other: a matrix for each, null where it throws, with a last column for every selected parameter. */
    record Answers(RustAnalytical.Status status, double[][] matrices) {
        static final double[] NOT_ASKED = {};

        /** Asks as a user would, or without the rest of the propagation. */
        static Answers of(AbstractAnalyticalPropagator p, List<AbsoluteDate> dates, boolean whole) {
            Orbit start = p.getInitialState().getOrbit();
            MatricesHarvester harvester = p.setupMatricesComputation("stm", null, null);
            RustAnalytical.Status status = RustAnalytical.Status.OK;
            try { ((AbstractAnalyticalMatricesHarvester) harvester).getGradientConverter().getPropagator(); }
            catch (OrekitException | OrekitIllegalArgumentException e) { status = AnalyticalParity.reason(e); }
            catch (MathIllegalArgumentException e) { if (e.getSpecifier() != LocalizedCoreFormats.SINGULAR_MATRIX) throw e; status = RustAnalytical.Status.SINGULAR; }
            double[][] matrices = new double[dates.size()][];
            for (int j = 0; j < matrices.length; j++) {
                try {
                    SpacecraftState s = null;
                    // where the model for plain numbers fails, Orekit does not ask the harvester at all, so this does
                    if (whole) try { s = p.propagate(dates.get(j)); } catch (OrekitException | OrekitIllegalArgumentException | MathIllegalArgumentException e) { }
                    boolean known = s != null;
                    if (!known) s = new SpacecraftState(new CartesianOrbit(new TimeStampedPVCoordinates(dates.get(j), start.getPVCoordinates()), start.getFrame(), start.getMu()));
                    @SuppressWarnings("unchecked")
                    double[] stm = known ? null : ((AdditionalDataProvider<double[]>) harvester).getAdditionalData(s);
                    RealMatrix a = known ? harvester.getStateTransitionMatrix(s) : null, b = harvester.getParametersJacobian(s);
                    int width = 6 + (b == null ? 0 : b.getColumnDimension());
                    double[] m = new double[6 * width];
                    for (int k = 0; k < 6; k++) for (int l = 0; l < width; l++) m[width * k + l] = l >= 6 ? b.getEntry(k, l - 6) : known ? a.getEntry(k, l) : stm[6 * k + l];
                    matrices[j] = m;
                } catch (OrekitException | OrekitIllegalArgumentException | MathIllegalArgumentException e) { }
                // an open orbit whose anomaly is not found, though the matrix does not need it
                catch (MathIllegalStateException e) { Arrays.fill(matrices, j, matrices.length, NOT_ASKED); break; }
            }
            return new Answers(status, matrices);
        }
    }

    /** What Orekit gives for one orbit: the start of its propagator, and the matrices. */
    record Expected(Orbit start, double m2, List<AbsoluteDate> dates, Answers answers) { }

    /** For two-body motion any conic. */
    static Orbit conic(SplittableRandom r, AbsoluteDate date) {
        if (r.nextInt(3) > 0) return AnalyticalParity.orbit(r, false, date);
        double e = 1 + Math.pow(10, 1.5 * r.nextDouble() - 1) * r.nextDouble(), q = 7e6 + 3e7 * r.nextDouble();
        double reach = Math.acos(-1 / e) * (1.8 * r.nextDouble() - 0.9);
        KeplerianOrbit k = new KeplerianOrbit(q / (1 - e), e, AnalyticalParity.inclination(r), 7 * r.nextDouble(), 7 * r.nextDouble(), reach,
            PositionAngleType.TRUE, AnalyticalParity.FRAME, date, AnalyticalParity.MU);
        return r.nextBoolean() ? k : OrbitParamsType.CARTESIAN.convertType(k);
    }

    static AbstractAnalyticalPropagator propagator(Theory theory, Orbit orbit, PropagationType type, double m2, SplittableRandom r) {
        FrameAlignedProvider attitude = new FrameAlignedProvider(orbit.getFrame());
        double[] c = FIELD.c();
        return switch (theory) {
            case KEPLER -> r.nextBoolean() ? new KeplerianPropagator(orbit, attitude) : new KeplerianPropagator(orbit, attitude, Constants.WGS84_EARTH_MU);
            case BROUWER_LYDDANE -> new BrouwerLyddanePropagator(orbit, attitude, 1000, FIELD.radius(), FIELD.mu(), c[0], c[1], c[2], c[3], type, m2);
            case ECKSTEIN_HECHLER -> new EcksteinHechlerPropagator(orbit, attitude, 1000, FIELD.radius(), FIELD.mu(), c[0], c[1], c[2], c[3], c[4], type);
        };
    }

    static List<AbsoluteDate> dates(AbsoluteDate start, SplittableRandom r) {
        List<AbsoluteDate> dates = new ArrayList<>();
        for (int j = 0; j < DATES; j++) {
            double size = switch (r.nextInt(6)) { case 0 -> 1e-3; case 1 -> 100; case 2 -> 1e8; case 3 -> 86400 * 30; default -> 86400; };
            dates.add(start.shiftedBy(size * (2 * r.nextDouble() - 1)));
        }
        // the start as the first date, twice, and between others: Orekit answers differently
        if (r.nextBoolean()) { dates.set(0, start); if (r.nextInt(4) == 0) dates.set(1, start); }
        dates.set(DATES / 2, start);
        return dates;
    }

    static Expected expected(Theory theory, PropagationType type, boolean drag, long seed) {
        SplittableRandom r = new SplittableRandom(seed);
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(1e9 * r.nextDouble());
        double m2 = theory == Theory.BROUWER_LYDDANE && r.nextInt(6) > 0 ? Math.pow(10, -15 + 4 * r.nextDouble()) * (r.nextInt(5) == 0 ? -1 : 1) : 0;
        while (true) {
            Orbit orbit = theory == Theory.KEPLER ? conic(r, date) : AnalyticalParity.orbit(r, theory == Theory.ECKSTEIN_HECHLER, date);
            AbstractAnalyticalPropagator p;
            // orbits without a model at all are the business of AnalyticalParity
            try { p = propagator(theory, orbit, type, m2, r); p.getInitialState().getPVCoordinates(); } catch (OrekitException | OrekitIllegalArgumentException e) { continue; }
            Orbit start = p.getInitialState().getOrbit();
            if (drag) ((BrouwerLyddanePropagator) p).getParametersDrivers().getFirst().setSelected(true);
            List<AbsoluteDate> dates = dates(date, r);
            return new Expected(start, m2, dates, Answers.of(p, dates, r.nextInt(8) == 0));
        }
    }

    static void compare(Theory theory, PropagationType type, boolean drag) {
        int width = drag ? 7 : 6, size = 6 * width;
        Expected[] java = new Expected[orbits];
        long seed = 100 * theory.ordinal() + 10 * type.ordinal() + (drag ? 1 : 0);
        IntStream.range(0, orbits).parallel().forEach(i -> java[i] = expected(theory, type, drag, 1_000_003 * seed + i));
        String name = theory.toString().toLowerCase().replace('_', '-') + (theory == Theory.KEPLER ? "" : " from " + type.toString().toLowerCase() + " elements") + (drag ? " with M2" : "");
        try (Arena arena = Arena.ofShared()) {
            MemorySegment out = arena.allocate(8L * size * orbits * DATES, 8);
            RustAnalytical.Status[] rust = RustMatrices.compute(theory, FIELD, Arrays.stream(java).map(Expected::start).toList(),
                Arrays.stream(java).mapToDouble(Expected::m2).toArray(), drag, RustTles.epochs(arena, Arrays.stream(java).flatMap(e -> e.dates.stream()).toList()), DATES, out, 4);
            failures += compare(name, width, Arrays.stream(java).map(Expected::answers).toList(), rust, out,
                (i, j) -> java[i].start + " after " + java[i].dates.get(j).durationFrom(java[i].start.getDate()) + " s");
        }
    }

    /** Prints and counts the differences; {@code what} describes a case and a date. */
    static long compare(String name, int width, List<Answers> java, RustAnalytical.Status[] rust, MemorySegment out, BiFunction<Integer, Integer, String> what) {
        long badStatus = 0, bad = 0, finite = 0, undefined = 0, thrown = 0, unknown = 0;
        Map<RustAnalytical.Status, Integer> reasons = new TreeMap<>();
        int size = 6 * width, dates = java.getFirst().matrices.length;
        for (int i = 0; i < rust.length; i++) {
            Answers want = java.get(i);
            reasons.merge(want.status, 1, Integer::sum);
            if (want.status != rust[i]) { if (badStatus++ == 0) System.out.println("first: " + what.apply(i, 0) + " java=" + want.status + " rust=" + rust[i]); continue; }
            if (want.status != RustAnalytical.Status.OK) continue;
            for (int j = 0; j < dates; j++) for (int k = 0; k < size; k++) {
                if (want.matrices[j] == Answers.NOT_ASKED) { unknown++; continue; }
                double x = out.getAtIndex(JAVA_DOUBLE, (long) size * (dates * i + j) + k), y = want.matrices[j] == null ? Double.NaN : want.matrices[j][k];
                if (want.matrices[j] == null) thrown++; else if (Double.isNaN(y)) undefined++; else finite++;
                if (!MathParity.same(x, y) && bad++ == 0) System.out.println("first: " + what.apply(i, j) + ", row " + k / width + ", column " + k % width + " java=" + y + " rust=" + x);
            }
        }
        System.out.printf("%-4s %s: %s, %,d differ%n", badStatus == 0 ? "PASS" : "FAIL", name, reasons, badStatus);
        System.out.printf("%-4s %s: %,d derivatives, %,d not a number, %,d thrown on%s, %,d differ%n", bad == 0 ? "PASS" : "FAIL", name, finite, undefined, thrown,
            unknown == 0 ? "" : String.format(", %,d not compared because Orekit finds no anomaly", unknown), bad);
        return badStatus + bad;
    }

    /** Orbits at many dates each, on one thread; Orekit starts from the state again at every date. {@code rust} gets the dates and the place for the matrices. */
    static void timing(String name, List<? extends AbstractAnalyticalPropagator> propagators, BiConsumer<MemorySegment, MemorySegment> rust) {
        int n = propagators.size(), m = 100;
        List<AbsoluteDate> dates = new ArrayList<>();
        List<AdditionalDataProvider<double[]>> harvesters = new ArrayList<>();
        SplittableRandom r = new SplittableRandom(1);
        for (AbstractAnalyticalPropagator p : propagators) {
            @SuppressWarnings("unchecked")
            var harvester = (AdditionalDataProvider<double[]>) p.setupMatricesComputation("stm", null, null);
            harvesters.add(harvester);
            for (int j = 0; j < m; j++) dates.add(p.getInitialState().getDate().shiftedBy(1 + 86400 * r.nextDouble()));
        }
        long best = Long.MAX_VALUE, ours = Long.MAX_VALUE;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment epochs = RustTles.epochs(arena, dates), out = arena.allocate(288L * n * m, 8);
            for (int run = 0; run < 5; run++) {
                long t0 = System.nanoTime();
                for (int i = 0; i < n * m; i++) {
                    Orbit o = propagators.get(i / m).getInitialState().getOrbit();
                    harvesters.get(i / m).getAdditionalData(new SpacecraftState(new CartesianOrbit(new TimeStampedPVCoordinates(dates.get(i), o.getPVCoordinates()), o.getFrame(), o.getMu())));
                }
                long t1 = System.nanoTime();
                rust.accept(epochs, out);
                best = Math.min(best, t1 - t0);
                ours = Math.min(ours, System.nanoTime() - t1);
            }
        }
        System.out.printf("%s matrix, 1 thread: java %.2f us, rust %.2f us%n", name, best / 1e3 / n / m, ours / 1e3 / n / m);
    }

    static void timing(Theory theory) {
        SplittableRandom r = new SplittableRandom(theory.ordinal());
        List<Orbit> starts = new ArrayList<>();
        for (int i = 0; i < 20; i++) starts.add(new KeplerianOrbit(7.2e6, 0.01 + 0.02 * r.nextDouble(), 0.3 + 0.6 * r.nextDouble(), r.nextDouble(), r.nextDouble(), r.nextDouble(),
            PositionAngleType.MEAN, AnalyticalParity.FRAME, AbsoluteDate.J2000_EPOCH, FIELD.mu()));
        timing(theory.toString().toLowerCase().replace('_', '-'), starts.stream().map(o -> propagator(theory, o, PropagationType.OSCULATING, 0, r)).toList(),
            (dates, out) -> RustMatrices.compute(theory, FIELD, starts, null, false, dates, 100, out, 1));
    }

    public static void main(String[] args) {
        Setup.orekitData();
        if (args.length > 0) orbits = Integer.parseInt(args[0]);
        compare(Theory.KEPLER, PropagationType.OSCULATING, false);
        for (PropagationType type : PropagationType.values()) {
            compare(Theory.BROUWER_LYDDANE, type, false);
            compare(Theory.BROUWER_LYDDANE, type, true);
            compare(Theory.ECKSTEIN_HECHLER, type, false);
        }
        if (args.length == 0) for (Theory theory : Theory.values()) timing(theory);
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
