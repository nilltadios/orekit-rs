package org.orekit.rust;

import java.lang.foreign.*;
import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.exception.*;
import org.hipparchus.linear.*;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.AbstractAnalyticalPropagator;
import org.orekit.propagation.analytical.gnss.GNSSPropagator;
import org.orekit.propagation.analytical.gnss.data.GNSSOrbitalElements;
import org.orekit.propagation.analytical.tle.*;
import org.orekit.propagation.covariance.*;
import org.orekit.rust.RustCovariance.*;
import org.orekit.rust.RustMatrices.Theory;
import org.orekit.time.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares covariances carried along with orbit models with those of Orekit's StateCovarianceMatrixProvider on the same propagators, bit for bit. */
public final class CovarianceParity {
    static final int DATES = 6;
    static long failures = 0;

    static final List<Representation> SETS = Arrays.stream(OrbitParamsType.values()).flatMap(t -> Arrays.stream(t == OrbitParamsType.CARTESIAN ? new PositionAngleType[] {PositionAngleType.TRUE}
        : PositionAngleType.values()).map(a -> new Representation(t, a))).toList();

    /** Any variables or local orbital frame; those that rotate only if asked for. */
    static Representation any(SplittableRandom r, boolean rotating) {
        if (r.nextInt(3) > 0) return SETS.get(r.nextInt(SETS.size()));
        List<LOFType> frames = Arrays.stream(LOFType.values()).filter(f -> rotating || f.isQuasiInertial()).toList();
        return new Representation(frames.get(r.nextInt(frames.size())));
    }

    /** The covariance at some dates, one after the other, null where Orekit throws. */
    static double[][] orekit(AbstractAnalyticalPropagator p, List<AbsoluteDate> dates, RealMatrix covariance, Representation about, Representation to) {
        SpacecraftState start = p.getInitialState();
        Frame frame = start.getFrame();
        StateCovariance reference = about.frame() == null ? new StateCovariance(covariance, start.getDate(), frame, about.type(), about.angle()) : new StateCovariance(covariance, start.getDate(), about.frame());
        var provider = new StateCovarianceMatrixProvider("covariance", "stm", p.setupMatricesComputation("stm", null, null), reference);
        p.addAdditionalDataProvider(provider);
        double[][] all = new double[dates.size()][];
        for (int j = 0; j < all.length; j++) {
            try {
                SpacecraftState s = p.propagate(dates.get(j));
                Orbit o = s.getOrbit();
                StateCovariance c = provider.getStateCovariance(s);
                if (!to.equals(about)) {
                    if (to.frame() != null) c = c.changeCovarianceFrame(o, to.frame());
                    else c = about.frame() == null ? provider.getStateCovariance(s, to.type(), to.angle()) : provider.getStateCovariance(s, frame).changeCovarianceType(o, to.type(), to.angle());
                }
                all[j] = Arrays.stream(c.getMatrix().getData()).flatMapToDouble(Arrays::stream).toArray();
            } catch (OrekitException e) {
                // as in MatricesParity: an open orbit of a navigation message whose anomaly is not found, though the matrix does not need it
                if (p instanceof GNSSPropagator && e.getSpecifier() == OrekitMessages.UNABLE_TO_COMPUTE_HYPERBOLIC_ECCENTRIC_ANOMALY) { Arrays.fill(all, j, all.length, MatricesParity.Answers.NOT_ASKED); break; }
            } catch (OrekitIllegalArgumentException | MathRuntimeException e) { }
        }
        return all;
    }

    interface Rust { RustAnalytical.Status[] along(Reference reference, MemorySegment dates, MemorySegment out); }

    /** @param make propagator of a case, which is new each time */
    static void compare(String name, List<? extends Supplier<? extends AbstractAnalyticalPropagator>> make, List<List<AbsoluteDate>> dates, Representation about, Representation to, SplittableRandom r, Rust rust) {
        int n = make.size();
        RealMatrix[] given = new RealMatrix[n];
        for (int i = 0; i < n; i++) {
            double s = Math.pow(10, 3 * r.nextDouble());
            boolean cartesian = about.type() == OrbitParamsType.CARTESIAN;
            double[] sigma = {s, cartesian ? s : s / 7e6, cartesian ? s : s / 7e6, cartesian ? s / 1e3 : s / 7e6, cartesian ? s / 1e3 : s / 7e6, cartesian ? s / 1e3 : s / 7e6};
            given[i] = CollisionParity.matrix(r, sigma);
        }
        try (Arena arena = Arena.ofShared()) {
            MemorySegment out = arena.allocate(288L * n * DATES, 8);
            RustAnalytical.Status[] status = rust.along(new Reference(given, about, to), RustTles.epochs(arena, dates.stream().flatMap(List::stream).toList()), out);
            List<double[][]> java = IntStream.range(0, n).parallel().mapToObj(i -> orekit(make.get(i).get(), dates.get(i), given[i], about, to)).toList();
            long bad = 0, finite = 0, undefined = 0, thrown = 0, unknown = 0;
            for (int i = 0; i < n; i++) for (int j = 0; j < DATES; j++) for (int k = 0; k < 36; k++) {
                double[] want = java.get(i)[j];
                if (want == MatricesParity.Answers.NOT_ASKED) { unknown++; continue; }
                double x = out.getAtIndex(JAVA_DOUBLE, 36L * (DATES * i + j) + k), y = want == null ? Double.NaN : want[k];
                // at the start Orekit has a matrix even where the model has none
                if (status[i] != RustAnalytical.Status.OK) { if (k == 0) thrown += 36; continue; }
                if (want == null) thrown++; else if (Double.isNaN(y)) undefined++; else finite++;
                if (!MathParity.same(x, y) && bad++ == 0)
                    System.out.println("first: " + about + " to " + to + ", " + make.get(i).get().getInitialState().getOrbit() + ", date " + j + ", value " + k + " java=" + (want == null ? "thrown" : y) + " rust=" + x);
            }
            failures += bad;
            total.merge(name, new long[] {finite, undefined, thrown, bad, unknown}, (a, b) -> IntStream.range(0, 5).mapToLong(k -> a[k] + b[k]).toArray());
        }
    }

    static final Map<String, long[]> total = new LinkedHashMap<>();

    static List<AbsoluteDate> dates(AbsoluteDate start, SplittableRandom r) {
        List<AbsoluteDate> dates = new ArrayList<>(MatricesParity.dates(start, r).subList(0, DATES));
        dates.set(DATES / 2, start);
        return dates;
    }

    /** An orbit stored as each set of variables in turn, from elements or from position and velocity. */
    static Orbit stored(Orbit o, SplittableRandom r) {
        OrbitParamsType type = o.getA() < 0 ? r.nextBoolean() ? OrbitParamsType.CARTESIAN : OrbitParamsType.KEPLERIAN : OrbitParamsType.values()[r.nextInt(4)];
        Orbit converted = type.convertType(o);
        return switch (converted) {
            case KeplerianOrbit k when r.nextBoolean() -> new KeplerianOrbit(o.getPVCoordinates(), o.getFrame(), o.getMu());
            case CircularOrbit k when r.nextBoolean() -> new CircularOrbit(o.getPVCoordinates(), o.getFrame(), o.getMu());
            case EquinoctialOrbit k when r.nextBoolean() -> new EquinoctialOrbit(o.getPVCoordinates(), o.getFrame(), o.getMu());
            default -> converted;
        };
    }

    static void models(Theory theory, PropagationType type, int n, long seed) {
        SplittableRandom r = Seeds.random(seed);
        List<Orbit> starts = new ArrayList<>();
        List<Supplier<AbstractAnalyticalPropagator>> make = new ArrayList<>();
        List<List<AbsoluteDate>> dates = new ArrayList<>();
        double[] m2 = new double[n];
        while (starts.size() < n) {
            AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(1e9 * r.nextDouble());
            double drag = theory == Theory.BROUWER_LYDDANE && r.nextInt(6) > 0 ? Math.pow(10, -15 + 4 * r.nextDouble()) : 0;
            long key = r.nextLong();
            try {
                Orbit orbit = stored(theory == Theory.KEPLER ? MatricesParity.conic(r, date) : AnalyticalParity.orbit(r, theory == Theory.ECKSTEIN_HECHLER, date), r);
                Supplier<AbstractAnalyticalPropagator> p = () -> MatricesParity.propagator(theory, orbit, type, drag, Seeds.random(key));
                Orbit start = p.get().getInitialState().getOrbit();
                start.getPVCoordinates();
                m2[starts.size()] = drag;
                starts.add(start);
                make.add(p);
                dates.add(dates(date, r));
            } catch (OrekitException | OrekitIllegalArgumentException e) { }
        }
        Representation about = any(r, theory == Theory.KEPLER), to = r.nextInt(3) == 0 ? about : any(r, theory == Theory.KEPLER);
        compare(theory + (theory == Theory.KEPLER ? "" : " from " + type + " elements"), make, dates, about, to, r,
            (reference, epochs, out) -> RustCovariance.along(theory, MatricesParity.FIELD, type, starts, m2, reference, epochs, DATES, out, 4));
    }

    static void tles(RustContext ctx, int n, long seed) {
        SplittableRandom r = Seeds.random(seed);
        UTCScale utc = TimeScalesFactory.getUTC();
        List<TLE> sets = IntStream.range(0, n).mapToObj(i -> i % 2 == 0 ? TleMatricesParity.edge(r, utc) : Satellites.random(1 + r.nextInt(Satellites.KINDS.length - 1), r, utc)).toList();
        Frame teme = FramesFactory.getTEME();
        List<Supplier<TLEPropagator>> make = sets.stream().<Supplier<TLEPropagator>>map(t -> () -> TLEPropagator.selectExtrapolator(t, teme)).toList();
        Representation about = any(r, true), to = r.nextInt(3) == 0 ? about : any(r, true);
        try (RustTles tles = new RustTles(ctx, sets)) {
            compare("two-line elements", make, sets.stream().map(t -> dates(t.getDate(), r)).toList(), about, to, r,
                (reference, epochs, out) -> RustCovariance.along(tles, reference, epochs, DATES, out, 4));
        }
    }

    static void gnss(RustContext ctx, int n, long seed) {
        SplittableRandom r = Seeds.random(seed);
        boolean eme2000 = r.nextBoolean();
        Frame inertial = eme2000 ? FramesFactory.getEME2000() : FramesFactory.getGCRF();
        List<GNSSOrbitalElements<?>> messages = IntStream.range(0, n).<GNSSOrbitalElements<?>>mapToObj(i -> i % 3 == 0 ? GnssMatricesParity.edge(r) : GnssParity.random(i % 5, i % 3 == 1)).toList();
        Representation about = any(r, false), to = r.nextInt(3) == 0 ? about : any(r, false);
        try (Arena arena = Arena.ofShared()) {
            MemorySegment words = RustGnss.messages(arena, messages);
            compare("navigation satellites", messages.stream().<Supplier<AbstractAnalyticalPropagator>>map(m -> () -> GnssMatricesParity.propagator(m, inertial, GnssParity.itrf)).toList(),
                messages.stream().map(m -> dates(m.getDate(), r)).toList(), about, to, r,
                (reference, epochs, out) -> RustCovariance.along(ctx, words, eme2000, reference, epochs, DATES, out, 4));
        }
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData();
        int rounds = args.length > 0 ? Integer.parseInt(args[0]) : 100;
        GnssParity.itrf = new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF");
        try (RustContext ctx = new RustContext(data)) {
            // with "trees" only the covariances in frames of trees
            for (int i = 0; i < rounds && !List.of(args).contains("trees"); i++) {
                models(Theory.KEPLER, PropagationType.OSCULATING, 40, 10L * i);
                for (PropagationType type : PropagationType.values()) {
                    models(Theory.BROUWER_LYDDANE, type, 10, 10L * i + 1 + type.ordinal());
                    models(Theory.ECKSTEIN_HECHLER, type, 10, 10L * i + 3 + type.ordinal());
                }
                tles(ctx, 10, 10L * i + 5);
                if (i % 4 == 0) gnss(ctx, 10, 10L * i + 6);
            }
        }
        total.forEach((name, t) -> System.out.printf("%-4s %s: %,d values of covariances, %,d not a number, %,d thrown on%s, %,d differ%n", t[3] == 0 ? "PASS" : "FAIL", name, t[0], t[1], t[2],
            t[4] == 0 ? "" : String.format(", %,d not compared because Orekit finds no anomaly", t[4]), t[3]));
        try (OrbitCovariances orbits = new OrbitCovariances(data)) {
            orbits.changes(10 * rounds, 1);
            orbits.propagated(4 * rounds, 2);
        }
        failures += InterpolationParity.failures + BodyFramesParity.failures;
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
