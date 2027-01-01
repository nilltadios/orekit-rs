package org.orekit.rust;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.potential.GravityFieldFactory;
import org.orekit.gnss.SatelliteSystem;
import org.orekit.propagation.SpacecraftState;
import org.orekit.rust.MeasurementParity.*;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

import static org.orekit.rust.MeasurementParity.*;

/** Compares phases that antennas turn with Orekit's modifiers of wind-up, bit for bit: many in a row that share a modifier, and orbits found from them. */
public final class WindUpParity {
    /** Sets the angle back to zero, as Rust does with each call. */
    record Start<T extends ObservedMeasurement<T>>(AbstractWindUp<?> windUp) implements EstimationModifier<T> {
        public String getEffectName() { return "none"; }
        public List<ParameterDriver> getParametersDrivers() { return List.of(); }
        public void modifyWithoutDerivatives(EstimatedMeasurementBase<T> estimated) { windUp.setAngularWindUp(0); }
    }

    static Dipoles dipoles(Dipole d, Antenna axes) { return new Dipoles(d.getPrimary(), d.getSecondary(), axes.axes(), axes.offset()); }

    /** Two antennas, with the dipoles in the axes {@code own} and {@code other}. */
    record Two(Dipole first, Dipole second, Antenna own, Antenna other) {
        static Two some(SplittableRandom r, int i) { return new Two(dipole(r), dipole(r), CorrectionParity.antenna(r, i), CorrectionParity.antenna(r, i / 3)); }

        AbstractWindUp<?> java(ObservedMeasurement<?> m) {
            return switch (m) {
                case Phase x -> new WindUpFactory().getWindUp(SatelliteSystem.GPS, 1, first, "x");
                case OneWayGNSSPhase x -> new OneWayGNSSWindUpFactory().getWindUp(SatelliteSystem.GPS, 1, second, "x", first, CorrectionParity.attitude(other));
                default -> new InterSatellitesWindUpFactory().getWindUp(SatelliteSystem.GPS, 1, second, SatelliteSystem.GPS, 2, first);
            };
        }

        Effect rust(int pair, boolean station) { return Effect.windUp(pair, dipoles(first, CorrectionParity.rounded(own)), station ? Dipoles.STATION : dipoles(second, CorrectionParity.rounded(other))); }
    }

    /** For an estimation: how the antennas of the satellite, of four stations and of three others turn the phase. An object is for one run. */
    static final class Turning {
        private final List<Two> links;
        private final AbstractWindUp<?>[] made = new AbstractWindUp<?>[7];

        Turning(SplittableRandom r) {
            Dipole own = dipole(r);
            // a propagator points the axes of the satellite along those of GCRF
            links = IntStream.range(0, 3).mapToObj(k -> new Two(own, dipole(r), new Antenna(Vector3D.ZERO, null, Rotation.IDENTITY), CorrectionParity.antenna(r, k))).toList();
        }

        private static int number(EstimationParity.Plan p) { return p.link() == null ? p.from() : 4 + p.from(); }

        void add(EstimationParity.Plan p, ObservedMeasurement<?> m) {
            int k = number(p);
            if (made[k] == null) made[k] = links.get(Math.max(0, k - 4)).java(m);
            CorrectionParity.add(m, made[k]);
            CorrectionParity.add(m, new CorrectionParity.Asking<>());
        }

        Stream<Effect> effects(EstimationParity.Plan p) { return Stream.of(links.get(Math.max(0, number(p) - 4)).rust(number(p), p.link() == null)); }
    }

    static boolean isPhase(EstimationParity.Plan p) { return p.kind() == Kind.PHASE || p.link() == Link.PHASE; }

    /** Adds the wind-up, and in every other case what else changes a phase before and after it. Every 40 measurements share the antennas. */
    static List<Effect> correct(SplittableRandom r, int i, ObservedMeasurement<?> m, Two two, AbstractWindUp<?>[] shared, OneAxisEllipsoid earth) {
        if (i % 40 == 0) {
            shared[0] = two.java(m);
            CorrectionParity.add(m, new Start<>(shared[0]));
        }
        var sorts = new ArrayList<>(List.of(CorrectionParity.Sort.values()));
        Collections.shuffle(sorts, new Random(r.nextLong()));
        int before = i % 2 * r.nextInt(4), after = before + i % 2 * r.nextInt(4);
        List<Effect> effects = new ArrayList<>(others(r, m, sorts.subList(0, before), two, earth));
        CorrectionParity.add(m, shared[0]);
        effects.add(two.rust(i / 40, m instanceof Phase));
        effects.addAll(others(r, m, sorts.subList(before, after), two, earth));
        return effects;
    }

    private static List<Effect> others(SplittableRandom r, ObservedMeasurement<?> m, List<CorrectionParity.Sort> sorts, Two two, OneAxisEllipsoid earth) {
        return Objects.requireNonNullElse(CorrectionParity.correct(r, m, sorts, earth, two.own, two.other, CorrectionParity.known(r)), List.of());
    }

    static long atStations(PrintStream out, RustContext ctx, OneAxisEllipsoid earth, int n, AbsoluteDate start, boolean turned) {
        var r = Seeds.random(turned ? 1 : 0);
        var shared = new AbstractWindUp<?>[1];
        List<Case> all = new ArrayList<>();
        Two two = null;
        for (int i = 0; i < n; i++) {
            if (i % 40 == 0) two = Two.some(r, i / 40);
            Case c = ground(r, i, start, earth, Kind.PHASE, false, true, true, turned, false);
            Measurement m = c.rust();
            var effects = correct(r, i, c.java(), two, shared, earth);
            all.add(new Case(c.java(), new Measurement(m.kind(), m.twoWay(), m.date(), m.stateDate(), m.state(), m.station(), m.near(), m.axes(), m.second(), m.signal(), CorrectionParity.with(m.details(), effects)),
                CorrectionParity.turned(c.state(), two.own), c.numbers(), c.moves()));
        }
        return compareGround(out, "AT A STATION" + (turned ? ", turned Earth" : ""), ctx, earth, all);
    }

    static long atSatellites(PrintStream out, RustContext ctx, OneAxisEllipsoid earth, int n, AbsoluteDate start, Way way) {
        var r = Seeds.random(10 + way.ordinal());
        var shared = new AbstractWindUp<?>[1];
        List<Pair> all = new ArrayList<>();
        Two two = null;
        for (int i = 0; i < n; i++) {
            if (i % 40 == 0) two = Two.some(r, i / 40);
            Pair c = link(r, i, start, Link.PHASE, way, true);
            Between m = c.rust();
            var effects = correct(r, i, c.java(), two, shared, earth);
            SpacecraftState[] states = c.states().clone();
            for (int k = 0; k < states.length; k++) states[k] = CorrectionParity.turned(states[k], k == 0 ? two.own : two.other);
            all.add(new Pair(c.java(), new Between(m.kind(), m.way(), m.date(), m.states(), m.wavelength(), m.ambiguity(), CorrectionParity.with(m.details(), effects)), states, c.numbers()));
        }
        return compareLinks(out, name(Link.PHASE, way), ctx, earth, all);
    }

    /** The other measurements, whose value it must not change. */
    static long unchanged(PrintStream out, RustContext ctx, OneAxisEllipsoid earth, AbsoluteDate start) {
        List<Measurement> without = new ArrayList<>(), with = new ArrayList<>();
        var r = Seeds.random(20);
        for (Kind kind : Kind.values()) if (kind != Kind.PHASE) for (int i = 0; i < 20; i++) {
            Measurement m = ground(r, i, start, earth, kind, false, true, true).rust();
            without.add(m);
            with.add(new Measurement(m.kind(), m.twoWay(), m.date(), m.stateDate(), m.state(), m.station(), m.near(), m.axes(), m.second(), m.signal(), CorrectionParity.with(m.details(), List.of(Two.some(r, i).rust(i, true)))));
        }
        double[][] expected = RustMeasurements.values(ctx, earth, MU, without);
        return compare(out, ctx, "WITHOUT PHASES, the same as uncorrected", 2, 1, RustMeasurements.values(ctx, earth, MU, with), i -> expected[i]);
    }

    /** Orbits from phases only, with the fit, both filters and the smoother. */
    static long orbits(RustContext ctx, OneAxisEllipsoid earth, int n, AbsoluteDate start, int degree) {
        var field = degree == 0 ? null : GravityFieldFactory.getConstantNormalizedProvider(degree, degree, start);
        double mu = degree == 0 ? MU : field.getMu();
        String name = "ORBITS, " + (degree == 0 ? "two-body" : "gravity %dx%d".formatted(degree, degree));
        Supplier<List<ForceModel>> forces = () -> EstimationParity.forces("", earth, field, mu, 0, 0);
        try (RustGravity g = degree == 0 ? null : new RustGravity(field, start)) {
            var settings = new RustPropagation.Settings(g, null, Set.of(), false, null, 4, mu, Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, 0.001, 300, false, 1);
            var r = Seeds.random(30 + degree);
            List<EstimationParity.Case> cases = new ArrayList<>();
            while (cases.size() < n) {
                int i = cases.size();
                // some orbits come too close to the Earth to be followed
                try { cases.add(EstimationParity.make(r, i, start, mu, earth, forces.get(), 0, () -> new Turning(Seeds.random(i)))); } catch (OrekitException e) { }
            }
            long[][] sum = new long[4][4];
            var results = IntStream.range(0, n).parallel().mapToObj(i -> EstimationParity.compared(ctx, settings, cases.get(i), name + ", ", i, 0, forces)).toList();
            for (var x : results) {
                System.out.print(x.text());
                for (int k = 0; k < 4; k++) for (int j = 0; j < 4; j++) sum[k][j] += x.counts()[k][j];
            }
            String[] what = {"extended filter", "unscented filter", "both smoothed", "fit"};
            for (int k = 0; k < 4; k++) System.out.printf("%-4s %s, %s: %d cases, %,d values, %,d differ (%,d are missing)%n", sum[k][1] == 0 ? "PASS" : "FAIL", name, what[k], n, sum[k][0], sum[k][1], sum[k][2]);
            System.out.printf("     %d of %d fits find an orbit%n", results.stream().filter(x -> x.rms() != null).count(), n);
            return Arrays.stream(sum).mapToLong(s -> s[1]).sum();
        }
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 4_000, fits = args.length > 1 ? Integer.parseInt(args[1]) : 16;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        OneAxisEllipsoid earth = earth();
        long failures;
        try (RustContext ctx = new RustContext(data)) {
            CorrectionParity.open(ctx, earth, start);
            Moving.open(data, earth, start.shiftedBy(-10 * 86400), start.shiftedBy(120 * 86400));
            failures = inOrder(List.of(out -> atStations(out, ctx, earth, n, start, false), out -> atStations(out, ctx, earth, n / 4, start, true), out -> atSatellites(out, ctx, earth, n, start, Way.KNOWN),
                out -> atSatellites(out, ctx, earth, n, start, Way.ONE), out -> unchanged(out, ctx, earth, start)));
            for (int degree : new int[] {0, 8}) failures += orbits(ctx, earth, fits, start, degree);
            CorrectionParity.close();
            Moving.close();
        }
        System.out.println("  " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
