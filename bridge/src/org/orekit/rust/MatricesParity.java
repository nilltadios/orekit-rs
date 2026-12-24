package org.orekit.rust;

import java.lang.foreign.*;
import java.util.*;
import java.util.stream.IntStream;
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

    /** What Orekit gives for one orbit: the start of its propagator, then a matrix for each date, null where it throws. */
    record Expected(Orbit start, double m2, List<AbsoluteDate> dates, RustAnalytical.Status status, double[][] matrices) { }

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
            MatricesHarvester harvester = p.setupMatricesComputation("stm", null, null);
            List<AbsoluteDate> dates = dates(date, r);
            double[][] matrices = new double[DATES][];
            RustAnalytical.Status status = RustAnalytical.Status.OK;
            try { ((AbstractAnalyticalMatricesHarvester) harvester).getGradientConverter().getPropagator(); }
            catch (OrekitException | OrekitIllegalArgumentException e) { status = AnalyticalParity.reason(e); }
            // some as a user would, the others without the rest of the propagation
            boolean whole = r.nextInt(8) == 0;
            for (int j = 0; j < DATES; j++) {
                try {
                    SpacecraftState s = whole ? p.propagate(dates.get(j))
                        : new SpacecraftState(new CartesianOrbit(new TimeStampedPVCoordinates(dates.get(j), start.getPVCoordinates()), start.getFrame(), start.getMu()));
                    @SuppressWarnings("unchecked")
                    double[] stm = whole ? null : ((AdditionalDataProvider<double[]>) harvester).getAdditionalData(s);
                    RealMatrix a = whole ? harvester.getStateTransitionMatrix(s) : null, b = harvester.getParametersJacobian(s);
                    int width = drag ? 7 : 6;
                    double[] m = new double[6 * width];
                    for (int k = 0; k < 6; k++) {
                        for (int l = 0; l < 6; l++) m[width * k + l] = whole ? a.getEntry(k, l) : stm[6 * k + l];
                        if (drag) m[width * k + 6] = b.getEntry(k, 0);
                    }
                    matrices[j] = m;
                } catch (OrekitException | OrekitIllegalArgumentException e) {
                    if (theory != Theory.KEPLER) AnalyticalParity.reason(e);
                }
            }
            return new Expected(start, m2, dates, status, matrices);
        }
    }

    static void compare(Theory theory, PropagationType type, boolean drag) {
        int width = drag ? 7 : 6, size = 6 * width;
        Expected[] java = new Expected[orbits];
        long seed = 100 * theory.ordinal() + 10 * type.ordinal() + (drag ? 1 : 0);
        IntStream.range(0, orbits).parallel().forEach(i -> java[i] = expected(theory, type, drag, 1_000_003 * seed + i));
        long badStatus = 0, bad = 0, finite = 0, undefined = 0, thrown = 0;
        Map<RustAnalytical.Status, Integer> reasons = new TreeMap<>();
        String name = theory.toString().toLowerCase().replace('_', '-') + (theory == Theory.KEPLER ? "" : " from " + type.toString().toLowerCase() + " elements") + (drag ? " with M2" : "");
        try (Arena arena = Arena.ofShared()) {
            MemorySegment out = arena.allocate(8L * size * orbits * DATES, 8);
            RustAnalytical.Status[] rust = RustMatrices.compute(theory, FIELD, Arrays.stream(java).map(Expected::start).toList(),
                Arrays.stream(java).mapToDouble(Expected::m2).toArray(), drag, RustTles.epochs(arena, Arrays.stream(java).flatMap(e -> e.dates.stream()).toList()), DATES, out, 4);
            for (int i = 0; i < orbits; i++) {
                Expected want = java[i];
                reasons.merge(want.status, 1, Integer::sum);
                if (want.status != rust[i]) { if (badStatus++ == 0) System.out.println("first: " + want.start + " java=" + want.status + " rust=" + rust[i]); continue; }
                if (want.status != RustAnalytical.Status.OK) continue;
                for (int j = 0; j < DATES; j++) for (int k = 0; k < size; k++) {
                    double x = out.getAtIndex(JAVA_DOUBLE, (long) size * (DATES * i + j) + k), y = want.matrices[j] == null ? Double.NaN : want.matrices[j][k];
                    if (want.matrices[j] == null) thrown++; else if (Double.isNaN(y)) undefined++; else finite++;
                    if (!MathParity.same(x, y) && bad++ == 0)
                        System.out.println("first: " + want.start + " after " + want.dates.get(j).durationFrom(want.start.getDate()) + " s, row " + k / width + ", column " + k % width + " java=" + y + " rust=" + x);
                }
            }
        }
        failures += badStatus + bad;
        System.out.printf("%-4s %s: %s, %,d differ%n", badStatus == 0 ? "PASS" : "FAIL", name, reasons, badStatus);
        System.out.printf("%-4s %s: %,d derivatives, %,d not a number, %,d thrown on, %,d differ%n", bad == 0 ? "PASS" : "FAIL", name, finite, undefined, thrown, bad);
    }

    /** One orbit at many dates, on one thread; Orekit looks for the mean elements again at every date. */
    static void timing(Theory theory) {
        int n = 20, m = 100;
        List<Orbit> starts = new ArrayList<>();
        List<AbsoluteDate> dates = new ArrayList<>();
        List<AdditionalDataProvider<double[]>> harvesters = new ArrayList<>();
        SplittableRandom r = new SplittableRandom(theory.ordinal());
        for (int i = 0; i < n; i++) {
            KeplerianOrbit o = new KeplerianOrbit(7.2e6, 0.02 * r.nextDouble(), 0.3 + 0.6 * r.nextDouble(), r.nextDouble(), r.nextDouble(), r.nextDouble(),
                PositionAngleType.MEAN, AnalyticalParity.FRAME, AbsoluteDate.J2000_EPOCH, FIELD.mu());
            @SuppressWarnings("unchecked")
            var harvester = (AdditionalDataProvider<double[]>) propagator(theory, o, PropagationType.OSCULATING, 0, r).setupMatricesComputation("stm", null, null);
            harvesters.add(harvester);
            starts.add(o);
            for (int j = 0; j < m; j++) dates.add(o.getDate().shiftedBy(1 + 86400 * r.nextDouble()));
        }
        long java = Long.MAX_VALUE, rust = Long.MAX_VALUE;
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment epochs = RustTles.epochs(arena, dates), out = arena.allocate(288L * n * m, 8);
            for (int run = 0; run < 5; run++) {
                long t0 = System.nanoTime();
                for (int i = 0; i < n * m; i++) {
                    Orbit o = starts.get(i / m);
                    harvesters.get(i / m).getAdditionalData(new SpacecraftState(new CartesianOrbit(new TimeStampedPVCoordinates(dates.get(i), o.getPVCoordinates()), o.getFrame(), o.getMu())));
                }
                long t1 = System.nanoTime();
                RustMatrices.compute(theory, FIELD, starts, null, false, epochs, m, out, 1);
                java = Math.min(java, t1 - t0);
                rust = Math.min(rust, System.nanoTime() - t1);
            }
        }
        System.out.printf("%s matrix, 1 thread: java %.2f us, rust %.2f us%n", theory.toString().toLowerCase().replace('_', '-'), java / 1e3 / n / m, rust / 1e3 / n / m);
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
