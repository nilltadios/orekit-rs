package org.orekit.rust;

import java.io.ByteArrayInputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.Function;
import org.hipparchus.analysis.polynomials.PolynomialsUtils;
import org.orekit.forces.gravity.potential.*;
import org.orekit.models.earth.atmosphere.Atmosphere;
import org.orekit.propagation.PropagationType;
import org.orekit.propagation.semianalytical.dsst.forces.*;
import org.orekit.rust.RustMeanElements.*;
import org.orekit.time.*;

/** Compares mean elements and their derivatives with Orekit's DSST, bit for bit, for drag in every atmosphere and for gravity fields that change with time. */
public final class MeanForcesParity {
    static final double MU = MeanElementsParity.MU, RATE = MeanElementsParity.RATE;

    /** A gravity field file of Orekit's tests, up to a degree and order, and a date to begin with. */
    record Field(String name, RustGravity.Format format, String file, int degree, int order, DateComponents from) {
        byte[] read() throws Exception {
            var lines = Files.readAllLines(Path.of(System.getProperty("orekit.repo"), "src/test/resources/potential", file), StandardCharsets.ISO_8859_1).stream();
            // no pieces after June 2014
            if (name.contains("that end")) lines = lines.filter(l -> !l.contains(" 20500101.0000"));
            // so fast that the last bit of a drift shows
            if (name.contains("steep")) lines = lines.map(l -> l.contains("DOT") ? l.replaceFirst("E-1[01]", "E-07") : l);
            return String.join("\n", lines.toList()).concat("\n").getBytes(StandardCharsets.ISO_8859_1);
        }

        /** With coefficients as {@code GravityFields.getUnnormalizedProvider} has them. */
        UnnormalizedSphericalHarmonicsProvider java(byte[] file, int order) throws Exception {
            var reader = GravityFileParity.reader(format, false);
            reader.setMaxParseDegree(degree);
            reader.setMaxParseOrder(order);
            reader.loadData(new ByteArrayInputStream(file), "file");
            return new WrappingUnnormalized(reader.getProvider(false, degree, order));
        }
    }

    /** Orekit's own wrapper cannot be reached from here. */
    record WrappingUnnormalized(RawSphericalHarmonicsProvider raw) implements UnnormalizedSphericalHarmonicsProvider {
        public int getMaxDegree() { return raw.getMaxDegree(); }
        public int getMaxOrder() { return raw.getMaxOrder(); }
        public double getMu() { return raw.getMu(); }
        public double getAe() { return raw.getAe(); }
        public AbsoluteDate getReferenceDate() { return raw.getReferenceDate(); }
        public TideSystem getTideSystem() { return raw.getTideSystem(); }
        public UnnormalizedSphericalHarmonics onDate(AbsoluteDate date) {
            var h = raw.onDate(date);
            return new UnnormalizedSphericalHarmonics() {
                public double getUnnormalizedCnm(int n, int m) { return h.getRawCnm(n, m); }
                public double getUnnormalizedSnm(int n, int m) { return h.getRawSnm(n, m); }
                public AbsoluteDate getDate() { return date; }
            };
        }
    }

    static final List<Field> FIELDS = List.of(
        new Field("trends and waves 12x12", RustGravity.Format.ICGEM, "icgem-format/eigen-6s-truncated", 12, 12, new DateComponents(2024, 3, 1)),
        new Field("pieces 3x3", RustGravity.Format.ICGEM, "icgem-format/EIGEN-6S4-v2-truncated", 3, 3, new DateComponents(2014, 6, 5)),
        new Field("pieces that end 3x2", RustGravity.Format.ICGEM, "icgem-format/EIGEN-6S4-v2-truncated", 3, 2, new DateComponents(2014, 6, 5)),
        new Field("steep drifts of GRGS 8x5", RustGravity.Format.GRGS, "grgs-format/grim5-c1.txt", 8, 5, new DateComponents(2024, 3, 1)),
        new Field("drifts of SHM 5x5", RustGravity.Format.SHM, "shm-format/eigen_cg03c_coef", 5, 5, new DateComponents(2024, 3, 1)));

    private static Settings settings(RustEphemeris planets, UnnormalizedSphericalHarmonicsProvider zonal, UnnormalizedSphericalHarmonicsProvider tesseral, UnnormalizedSphericalHarmonicsProvider j2, AbsoluteDate date) {
        return new Settings(MU, zonal, tesseral, j2, date, RATE, planets, Set.of(), ForceParity.rustWeather, 4, ForceParity.RADIUS, ForceParity.FLATTENING, 100, 86400 * 5, PropagationType.MEAN, PropagationType.MEAN);
    }

    private static long both(RustContext ctx, Settings set, String name, Function<Job, List<DSSTForceModel>> models, int n, AbsoluteDate date) {
        return MeanElementsParity.all(ctx, set, name, models, n, date) + MeanPartialsParity.all(ctx, set, name, job -> {
            var list = new ArrayList<>(models.apply(job));
            list.add(new DSSTNewtonianAttraction(MU));
            return list;
        }, n, date);
    }

    static long drag(RustContext ctx, RustEphemeris planets, String model, int n) {
        String name = model + " drag";
        RustForces.Air air = ForceParity.sky(model, new SplittableRandom(model.hashCode())).rust();
        return both(ctx, settings(planets, null, null, null, ForceParity.DATE).with(air), name, job -> {
            Atmosphere java = ForceParity.sky(model, new SplittableRandom(model.hashCode())).java();
            return List.of(new DSSTAtmosphericDrag(java, job.dragCoefficient(), job.dragArea(), MU));
        }, n, ForceParity.DATE);
    }

    static long gravity(RustContext ctx, RustEphemeris planets, Field f, int n) throws Exception {
        byte[] file = f.read();
        var all = f.java(file, f.order);
        var date = new AbsoluteDate(f.from, TimeScalesFactory.getUTC());
        var body = ForceParity.earth.getBodyFrame();
        long bad = 0;
        try (var varying = new RustGravity.Varying(f.format, file, f.degree, f.order)) {
            bad += both(ctx, settings(planets, all, null, null, date).with(varying), "zonal terms with " + f.name, job -> List.of(new DSSTZonal(body, all)), n, date);
            bad += both(ctx, settings(planets, all, all, all, date).with(varying), "gravity with " + f.name, job -> List.of(new DSSTZonal(body, all), new DSSTTesseral(body, RATE, all), new DSSTJ2SquaredClosedForm(new ZeisModel(), all)), n, date);
        }
        return bad;
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 40;
        String titles = String.join(" ", args).replaceFirst("\\S+ ?", "");
        // these tables of Hipparchus break if several threads fill them, see F93
        for (int v = 0; v <= 100; v++) for (int w = 0; w <= 100; w++) PolynomialsUtils.createJacobiPolynomial(1, v, w);
        ForceParity.compare((ctx, planets, field, gravity) -> {
            boolean compared = false;
            for (String model : ForceParity.MODELS) if (wanted(titles, model + " drag")) { compared = true; ForceParity.failures += drag(ctx, planets, model, n); }
            for (Field f : FIELDS) if (wanted(titles, f.name)) { compared = true; ForceParity.failures += gravity(ctx, planets, f, n); }
            if (!compared) throw new IllegalArgumentException("no title is one of " + titles);
        });
    }

    private static boolean wanted(String titles, String name) { return Arrays.stream(titles.split(",")).anyMatch(name::contains); }
}
