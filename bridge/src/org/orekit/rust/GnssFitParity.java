package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.*;
import java.util.stream.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathIllegalStateException;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.data.DataContext;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.gnss.SatelliteSystem;
import org.orekit.orbits.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.analytical.KeplerianPropagator;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.propagation.conversion.*;
import org.orekit.rust.RustConversion.*;
import org.orekit.rust.RustGnssFactory.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

/**
 * Compares the elements of navigation satellites as parameters, their search from a state, and messages fitted to states, with Orekit, bit for bit.
 * Arguments: cases with factories and with states, fits, and a number for other random cases; -Dcase=7 runs only that case and tells what Orekit throws.
 */
public final class GnssFitParity {
    static final int ONE = Integer.getInteger("case", -1), ALL = RustGnssFactory.ALL;
    static final TimeScales SCALES = DataContext.getDefault().getTimeScales();

    /** The transforms of the exact frame, which are wanted again and again for the same dates. */
    record Remembered(TransformProvider exact, Map<AbsoluteDate, Transform> known) implements TransformProvider {
        @Override public Transform getTransform(AbsoluteDate d) {
            if (known.size() > 50000) known.clear();
            return known.computeIfAbsent(d, exact::getTransform);
        }
        @Override public <T extends CalculusFieldElement<T>> FieldTransform<T> getTransform(FieldAbsoluteDate<T> d) { return exact.getTransform(d); }
    }

    static final class Count {
        final String name;
        long cases, compared, refused, bad;
        int first = Integer.MAX_VALUE;
        String told;
        Count(String name) { this.name = name; }

        synchronized void add(int i, String what, long compared, long refused, String wrong) {
            cases++; this.compared += compared; this.refused += refused;
            if (wrong != null) { bad++; if (i < first) { first = i; told = "case " + i + ": " + what + "\n    " + wrong; } }
            if (ONE >= 0) System.out.println(what);
        }
        long report() {
            System.out.printf("%-4s %s: %,d cases, %,d numbers, %,d refused by both, %,d cases differ%n%s", bad == 0 ? "PASS" : "FAIL", name, cases, compared, refused, bad, bad == 0 ? "" : "  first: " + told + "\n");
            return bad;
        }
    }

    interface Attempt<T> { T get() throws Exception; }
    /** What Orekit gives, or null if it throws. */
    static <T> T tried(Attempt<T> a) {
        WHY.remove();
        try { return a.get(); }
        catch (Exception e) {
            if (ONE >= 0) System.out.println("  Orekit: " + e + " at " + e.getStackTrace()[0]);
            WHY.set(e);
            return null;
        }
    }
    /** What the last call of {@link #tried} on this thread has caught. */
    private static final ThreadLocal<Exception> WHY = new ThreadLocal<>();

    static String differ(String what, double[] java, double[] rust) {
        if (java == null || rust == null) return java == rust ? null : what + ": java " + (java == null ? "refuses" : "accepts") + ", rust " + (rust == null ? "refuses" : "accepts");
        for (int k = 0; k < java.length; k++) if (!MathParity.same(java[k], rust[k])) return what + " " + k + ": java " + java[k] + " rust " + rust[k];
        return null;
    }

    /** Word 37 of a message is its accuracy, which only some of Orekit's classes have. */
    static String differ(long[] java, long[] rust, boolean accuracy) {
        if (java == null || rust == null) return java == rust ? null : "java has " + (java == null ? "no" : "a") + " message, rust " + (rust == null ? "none" : "one");
        for (int k = 0; k < java.length; k++) {
            boolean nan = k > 2 && Double.isNaN(Double.longBitsToDouble(java[k])) && Double.isNaN(Double.longBitsToDouble(rust[k]));
            if (java[k] != rust[k] && !nan && (accuracy || k != 37)) return "word " + k + " of the message: java " + Long.toHexString(java[k]) + " (" + Double.longBitsToDouble(java[k]) + "), rust " + Long.toHexString(rust[k]) + " (" + Double.longBitsToDouble(rust[k]) + ")";
        }
        return null;
    }

    /** The same elements in a class for almanacs or newer messages, or as they are. */
    static GNSSOrbitalElements<?> dressed(SplittableRandom r, GNSSOrbitalElements<?> m) {
        GNSSDate toe = m.getTimeOfEphemeris(), toc = m.getTimeOfClock();
        KeplerianOrbit o = m.getOrbit();
        double[] v = {m.getADot(), m.getDeltaN0(), m.getDeltaN0Dot(), m.getIDot(), m.getOmegaDot(), m.getCuc(), m.getCus(), m.getCrc(), m.getCrs(), m.getCic(), m.getCis(), m.getAf0(), m.getAf1(), m.getAf2(), m.getTgd()};
        int prn = m.getPrn();
        boolean almanac = r.nextInt(3) == 0;
        if (!almanac && r.nextBoolean()) return m;
        return switch (toe.getSystem()) {
            case GPS -> !almanac ? m : new GPSAlmanac(SCALES, prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, "SEM", 3, 1, 0, 2);
            case GALILEO -> !almanac ? new GalileoNavigationMessage(SCALES, "FNAV", prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 7, 1, 1e-9, 2e-9, 3, 1)
                : new GalileoAlmanac(SCALES, prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, 0, 1, 2, 3);
            case BEIDOU -> !almanac ? new BeidouCivilianNavigationMessage(BeidouCivilianType.CNV2, SCALES, prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 7, 8,
                    1e-9, 2e-9, 3e-9, 1, 2, 3, 4, 5, 1, 0, 4e-9, 5e-9, 6e-9, BeidouSatelliteType.MEO)
                : new BeidouAlmanac(SCALES, prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, 1);
            case QZSS -> !almanac ? new QZSSCivilianNavigationMessage(false, SCALES, "CNAV", prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
                : new QZSSAlmanac(SCALES, prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, "QZSS", 1);
            default -> !almanac ? new NavICL1NvNavigationMessage(SCALES, "L1NV", prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc, toe, 1, 2, 1, 1e-9, 2e-9, 3e-9, 4e-9, 5e-9)
                : new NavICAlmanac(SCALES, prn, toe, o, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], toc);
        };
    }

    /** Usual satellites, wild orbits, and almost circular or equatorial ones. */
    static List<GNSSOrbitalElements<?>> messages(int n, long series) {
        SplittableRandom r = Seeds.random(77 + series);
        return IntStream.range(0, n).<GNSSOrbitalElements<?>>mapToObj(i -> dressed(r, i % 4 == 0 ? GnssMatricesParity.edge(r) : GnssParity.random(r.nextInt(5), i % 4 == 1))).toList();
    }

    @SuppressWarnings({"unchecked", "rawtypes"})
    static GNSSOrbitalElementsFactory<?> factory(GNSSOrbitalElements<?> m, Frame inertial, boolean blank) {
        if (!blank) return m.factory(inertial, GnssParity.itrf);
        try { return (GNSSOrbitalElementsFactory<?>) m.getClass().getMethod("baseFactory", Frame.class, Frame.class).invoke(m, inertial, GnssParity.itrf); } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    /** The parameters in the order of {@link RustGnssFactory#NAMES}. */
    static List<ParameterDriver> drivers(GNSSOrbitalElementsFactory<?> f) {
        return RustGnssFactory.NAMES.stream().<ParameterDriver>map(n -> { ParameterDriver d = f.getOrbitalParametersDrivers().findByName(n); return d != null ? d : f.getNonKeplerianParametersDrivers().findByName(n); }).toList();
    }

    static double[] numbers(GNSSOrbitalElementsFactory<?> f) {
        var all = drivers(f);
        return DoubleStream.concat(DoubleStream.concat(all.stream().mapToDouble(ParameterDriver::getValue), all.stream().mapToDouble(ParameterDriver::getReferenceValue)), DoubleStream.of(f.getMu())).toArray();
    }

    static double[] numbers(RustGnssFactory.Content c) { return DoubleStream.concat(DoubleStream.concat(Arrays.stream(c.values()), Arrays.stream(c.references())), DoubleStream.of(c.mu())).toArray(); }

    static AbsoluteDate date(SplittableRandom r, AbsoluteDate near) { return near.shiftedBy(switch (r.nextInt(4)) { case 0 -> 1e6 * (r.nextDouble() - 0.5); case 1 -> 7 * 86400.0 * r.nextInt(-1100, 1100); case 2 -> 3e9 * (r.nextDouble() - 0.7); default -> 3600 * r.nextInt(-48, 48); }); }

    /** Parameters set one after the other, new dates and elements from orbits, with the message and the derivatives after each change. */
    static void factories(RustContext ctx, int i, SplittableRandom r, GNSSOrbitalElements<?> m, Count n) {
        boolean eme2000 = r.nextBoolean(), blank = r.nextInt(3) == 0;
        Frame inertial = eme2000 ? FramesFactory.getEME2000() : FramesFactory.getGCRF();
        GNSSOrbitalElementsFactory<?> java = factory(m, inertial, blank);
        StringBuilder story = new StringBuilder(m.getClass().getSimpleName() + " " + m.getOrbit() + (blank ? " blank" : ""));
        String wrong = null;
        long compared = 0, refused = 0;
        try (RustGnssFactory rust = new RustGnssFactory(ctx, m, eme2000, blank)) {
            for (int step = r.nextInt(6); wrong == null; step--) {
                var c = rust.content();
                wrong = differ("number", numbers(java), numbers(c));
                boolean dated = java.getTimeOfEphemeris() != null;
                if (wrong == null) wrong = differ(dated ? RustGnss.fields(java.createFromDrivers()) : null, c.message(), !blank);
                compared += 2 * ALL + 1 + (dated ? 39 : 0);
                if (dated && wrong == null && r.nextInt(3) == 0) {
                    double[] by = rust.jacobians(), want = new double[72];
                    Arrays.fill(want, Double.NaN);
                    // without this date Orekit finds no derivatives, and message.factory forgets it (finding F299)
                    if (java instanceof AbstractNavigationMessageFactory<?> a) a.setTransmissionTime(java.getTimeOfEphemeris());
                    var p = tried(java::getJacobianWrtParameters);
                    var q = tried(java::getJacobianWrtCartesian);
                    if (java instanceof AbstractNavigationMessageFactory<?> a) a.setTransmissionTime(null);
                    for (int k = 0; k < 72; k++) if (k < 36 ? p != null : q != null) want[k] = (k < 36 ? p : q).getEntry(k % 36 / 6, k % 6);
                    if (q == null) refused++;
                    wrong = differ("derivative", want, by);
                    compared += 72;
                }
                if (step <= 0 || wrong != null) break;
                switch (r.nextInt(5)) {
                    case 0, 1 -> {
                        int k = r.nextInt(ALL);
                        ParameterDriver d = drivers(java).get(k);
                        double x = r.nextInt(4) == 0 ? switch (r.nextInt(5)) { case 0 -> 0; case 1 -> -1e9 * r.nextDouble(); case 2 -> 1e9 * r.nextDouble(); case 3 -> d.getMaxValue(); default -> d.getMinValue(); }
                            : k == 6 ? 604800 * r.nextDouble() : d.getValue() + d.getScale() * 1000 * (r.nextDouble() - 0.5);
                        boolean here = r.nextBoolean();
                        d.setValue(x);
                        if (here) d.setReferenceValue(x);
                        rust.set(k, x, here);
                        story.append("\n  parameter ").append(k).append(" = ").append(x).append(here ? " from here" : "");
                    }
                    case 2 -> {
                        AbsoluteDate d = date(r, m.getDate());
                        java.setDate(d);
                        rust.setDate(d);
                        story.append("\n  date ").append(d);
                    }
                    default -> {
                        Orbit o = orbit(r, m, inertial);
                        boolean accepted = tried(() -> { java.reset(o); return true; }) != null;
                        story.append("\n  orbit ").append(o).append(accepted ? "" : " refused");
                        if (!accepted) refused++;
                        if (rust.reset(o) != accepted) wrong = "rust " + (accepted ? "refuses" : "accepts") + " the orbit";
                    }
                }
            }
        }
        n.add(i, story.toString(), compared, refused, wrong);
    }

    /** Near that of the message or not, in any variables. */
    static Orbit orbit(SplittableRandom r, GNSSOrbitalElements<?> m, Frame frame) {
        while (true) try {
            Orbit o = r.nextInt(3) == 0 ? StateChangeParity.orbit(r, StateChangeParity.Model.KEPLER, date(r, m.getDate()))
                : StateChangeParity.dressed(r, GnssMatricesParity.propagator(m, frame, GnssParity.itrf).propagateOrbit(m.getDate().shiftedBy(r.nextBoolean() ? 0 : 1e5 * (r.nextDouble() - 0.5))));
            if (o.getFrame() != frame) o = StateChangeParity.dressed(r, new CartesianOrbit(o.getPVCoordinates(), frame, o.getMu()));
            // an angle of another kind
            if (r.nextInt(3) == 0 && o instanceof KeplerianOrbit k && k.getE() < 1) o = k.withCachedPositionAngleType(PositionAngleType.values()[r.nextInt(3)]);
            if (r.nextInt(3) == 0 && o instanceof CircularOrbit k) o = k.withCachedPositionAngleType(PositionAngleType.values()[r.nextInt(3)]);
            if (r.nextInt(3) == 0 && o instanceof EquinoctialOrbit k) o = k.withCachedPositionAngleType(PositionAngleType.values()[r.nextInt(3)]);
            if (!Double.isNaN(o.getPVCoordinates().getPosition().getX())) return o;
        } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; }
    }

    /** The elements that take the satellite to a state. */
    @SuppressWarnings({"unchecked", "rawtypes"})
    static void searches(RustContext ctx, int i, SplittableRandom r, GNSSOrbitalElements<?> m, Count n) {
        boolean eme2000 = r.nextBoolean();
        Frame inertial = eme2000 ? FramesFactory.getEME2000() : FramesFactory.getGCRF();
        Orbit o = orbit(r, m, inertial);
        if (r.nextInt(3) > 0) {
            var pv = o.getPVCoordinates();
            double size = Math.pow(10, -6 + 9 * r.nextDouble());
            o = new CartesianOrbit(new TimeStampedPVCoordinates(o.getDate(), pv.getPosition().add(StateChangeParity.kick(r, size)), pv.getVelocity().add(StateChangeParity.kick(r, 1e-3 * size))), inertial, o.getMu());
        }
        // straight up or down
        if (r.nextInt(10) == 0) { var p = o.getPosition(); o = new CartesianOrbit(new TimeStampedPVCoordinates(o.getDate(), p, p.scalarMultiply(1e-4 * r.nextDouble()).add(StateChangeParity.kick(r, Math.pow(10, -9 + 9 * r.nextDouble())))), inertial, o.getMu()); }
        SpacecraftState s = new SpacecraftState(o);
        GNSSOrbitalElements<?> want = tried(() -> (GNSSOrbitalElements<?>) GNSSPropagator.buildOrbitalElements(s, (GNSSOrbitalElements) m, new NonKeplerianDriversFactory(), GnssParity.itrf, FrameAlignedProvider.of(inertial), 1000));
        var got = RustGnssFactory.elements(ctx, m, eme2000, s);
        String wrong = differ(want == null ? null : RustGnss.fields(want), got == null ? null : got.message(), true);
        if (wrong == null && want != null) wrong = differ("attraction", new double[] {want.getOrbit().getMu()}, new double[] {got.mu()});
        n.add(i, m.getClass().getSimpleName() + " " + m.getOrbit() + " to " + o, want == null ? 0 : 40, want == null ? 1 : 0, wrong);
    }

    /** Positions and velocities that a changed message, a two-body orbit or another satellite gives. */
    static List<SpacecraftState> states(SplittableRandom r, GNSSOrbitalElements<?> m, Frame inertial, StringBuilder story) {
        while (true) try {
            int kind = r.nextInt(8), count = r.nextInt(20) == 0 ? 1 : 2 + r.nextInt(14);
            double span = r.nextInt(8) == 0 ? 0 : Math.pow(10, 2 + 3.5 * r.nextDouble()), back = r.nextInt(3) == 0 ? r.nextDouble() : 0, error = r.nextBoolean() ? 0 : Math.pow(10, -3 + 6 * r.nextDouble());
            var satellite = GnssMatricesParity.propagator(m, inertial, GnssParity.itrf);
            var other = kind < 6 ? null : new KeplerianPropagator(kind == 6 ? satellite.propagateOrbit(m.getDate()) : orbit(r, m, inertial));
            List<SpacecraftState> out = new ArrayList<>();
            for (double x : r.doubles(count, -back, 1).sorted().toArray()) {
                AbsoluteDate d = out.isEmpty() && r.nextBoolean() ? m.getDate() : m.getDate().shiftedBy(span * x);
                out.add(ConversionParity.moved(r, other == null ? satellite.propagateOrbit(d) : other.propagateOrbit(d), error));
            }
            story.append(kind < 6 ? ", states of the message" : kind == 6 ? ", states of two-body motion" : ", states of another satellite").append(", ").append(count).append(" dates in ").append((float) span).append(" s, error ").append((float) error);
            return out;
        } catch (RuntimeException e) { if (!StateChangeParity.known(e)) throw e; }
    }

    static void fits(RustContext ctx, int i, SplittableRandom r, GNSSOrbitalElements<?> m, Count n) {
        boolean eme2000 = r.nextBoolean();
        Frame inertial = eme2000 ? FramesFactory.getEME2000() : FramesFactory.getGCRF();
        StringBuilder story = new StringBuilder(m.getClass().getSimpleName() + " " + m.getOrbit());
        List<SpacecraftState> states = states(r, m, inertial, story);
        GNSSOrbitalElementsFactory<?> java = factory(m, inertial, false);
        String wrong = null;
        try (RustGnssFactory rust = new RustGnssFactory(ctx, m, eme2000, false)) {
            var all = drivers(java);
            // mostly without the wrong rate of the mean motion that Orekit's factories have
            if (r.nextInt(5) > 0) { all.get(9).setValue(m.getDeltaN0Dot()); all.get(9).setReferenceValue(m.getDeltaN0Dot()); rust.set(9, m.getDeltaN0Dot(), true); }
            double far = r.nextInt(6) == 0 ? 1e6 : Math.pow(10, 4 * r.nextDouble());
            for (int k = 0; k < 18; k++) if (k != TIME && (k < 6 || r.nextInt(4) == 0)) {
                ParameterDriver d = all.get(k);
                double x = d.getValue() + d.getScale() * far * (2 * r.nextDouble() - 1);
                boolean here = r.nextInt(4) > 0;
                d.setValue(x);
                if (here) d.setReferenceValue(x);
                rust.set(k, x, here);
            }
            // a satellite that rushes outwards on hyperbolas, some of which Orekit cannot compute
            if (i % 25 == 7) {
                double x = Math.pow(10, 5 + 5 * Seeds.random(i).nextDouble());
                all.get(7).setValue(x);
                rust.set(7, x, false);
            }
            var builder = new GNSSPropagatorBuilder<>(java);
            int free = 0x3f, others = r.nextInt(3);
            if (r.nextInt(4) == 0) { free = r.nextInt(1, 64); for (int k = 0; k < 6; k++) java.getOrbitalParametersDrivers().getDrivers().get(k).setSelected((free >> k & 1) != 0); }
            for (int k = 0; k < others; k++) free |= 1 << 6 + r.nextInt(15);
            if (r.nextInt(30) == 0) free |= 0x7fff << 6;
            int chosen = free;
            Request q = new Request(Math.pow(10, 1 - 5 * r.nextDouble()), r.nextInt(8) == 0 ? 1 + r.nextInt(5) : 40, r.nextInt(3) == 0);
            story.append(", start ").append((float) far).append(" steps away, free ").append(Integer.toBinaryString(free)).append(", ").append(q);
            var converter = new FiniteDifferencePropagatorConverter(builder, q.threshold(), q.iterations());
            Fitted want = tried(() -> {
                try { converter.convert(states, q.onlyPositions(), IntStream.range(6, ALL).filter(k -> (chosen >> k & 1) != 0).mapToObj(RustGnssFactory.NAMES::get).toList()); }
                catch (MathIllegalStateException e) {
                    if (ONE >= 0) System.out.println("  Orekit: " + e);
                    WHY.set(e);
                    return new Fitted(e.getSpecifier() instanceof OrekitMessages ? Outcome.NO_ORBIT : Outcome.NOT_CONVERGED, Double.NaN, Double.NaN);
                }
                return new Fitted(Outcome.FITTED, converter.getRMS(), converter.getEvaluations());
            });
            if (want == null) want = new Fitted(Outcome.NO_ORBIT, Double.NaN, Double.NaN);
            Fitted got = rust.fit(free, states.stream().map(s -> new Place(s.getDate(), s.getPVCoordinates(), s.getOrbit().getMu())).toList(), q);
            wrong = want.equals(got) ? null : "java " + want + ", rust " + got;
            if (wrong == null && want.outcome() != Outcome.FITTED) wrong = RustErrors.difference(RustErrors.of(WHY.get()), WHY.get(), RustErrors.last(null, ""), false);
            // also what is left after a failure
            if (wrong == null) wrong = differ("number", numbers(java), numbers(rust.content()));
            if (wrong == null) wrong = differ(RustGnss.fields(java.createFromDrivers()), rust.content().message(), true);
            story.append(", ").append(want);
            n.add(i, story.toString(), 2 * ALL + 42, want.outcome() == Outcome.FITTED ? 0 : 1, wrong);
        }
    }

    static final int TIME = 6;

    interface One { void run(int i, SplittableRandom r, GNSSOrbitalElements<?> m, Count n); }

    static long all(String name, int cases, long seed, List<GNSSOrbitalElements<?>> messages, One one) {
        Count n = new Count(name);
        IntStream.range(0, cases).filter(i -> ONE < 0 || i == ONE).parallel().forEach(i -> {
            try { one.run(i, Seeds.random(seed + 1_000_003L * i), messages.get(i), n); }
            catch (RuntimeException | Error e) { n.add(i, e.toString(), 0, 0, Arrays.stream(e.getStackTrace()).limit(6).map(Object::toString).collect(Collectors.joining("\n    "))); }
        });
        return n.report();
    }

    /** One thread; the frame of the Earth is known, as between two dates that are asked for twice. */
    static void timing(RustContext ctx, GNSSOrbitalElements<?> m) {
        Frame inertial = FramesFactory.getGCRF();
        var truth = GnssMatricesParity.propagator(m, inertial, GnssParity.itrf);
        List<SpacecraftState> states = IntStream.range(0, 50).mapToObj(k -> truth.propagate(m.getDate().shiftedBy(600.0 * k))).toList();
        List<Place> places = states.stream().map(s -> new Place(s.getDate(), s.getPVCoordinates(), s.getOrbit().getMu())).toList();
        double[] best = {1e9, 1e9};
        for (int turn = 0; turn < 12; turn++) {
            var java = factory(m, inertial, false);
            try (RustGnssFactory rust = new RustGnssFactory(ctx, m, false, false)) {
                for (int k = 0; k < 6; k++) { double x = java.getOrbitalParametersDrivers().getDrivers().get(k).getValue() * (1 + 1e-5); drivers(java).get(k).setValue(x); rust.set(k, x, false); }
                long t0 = System.nanoTime();
                new FiniteDifferencePropagatorConverter(new GNSSPropagatorBuilder<>(java), 1e-3, 40).convert(states, false, List.of("GnssDeltaN0Dot"));
                long t1 = System.nanoTime();
                rust.fit(0x3f | 1 << 9, places, new Request(1e-3, 40, false));
                long t2 = System.nanoTime();
                best[0] = Math.min(best[0], (t1 - t0) / 1e6);
                best[1] = Math.min(best[1], (t2 - t1) / 1e6);
            }
        }
        System.out.printf("INFO a GPS satellite fitted to 50 states, 7 parameters: Orekit %.1f ms with known frames, Rust %.2f ms with frames (%.0fx)%n", best[0], best[1], best[0] / best[1]);
    }

    public static void main(String[] args) throws Exception {
        Path data = Setup.orekitData();
        int cases = args.length > 0 ? Integer.parseInt(args[0]) : 3000, fits = args.length > 1 ? Integer.parseInt(args[1]) : 400;
        long series = args.length > 2 ? Long.parseLong(args[2]) : 0, bad = 0;
        StateChangeParity.gcrf = FramesFactory.getGCRF();
        GnssParity.itrf = new Frame(FramesFactory.getGCRF(), new Remembered(new ExactEarth(false), new ConcurrentHashMap<>()), "exact ITRF");
        var messages = messages(Math.max(cases, fits), series);
        long seed = 1_000_000_007L * series;
        try (RustContext ctx = new RustContext(data)) {
            bad += all("parameters of messages, and elements from orbits", cases, seed + 1, messages, (i, r, m, n) -> factories(ctx, i, r, m, n));
            bad += all("elements for a state, with the corrections kept", cases, seed + 2, messages, (i, r, m, n) -> searches(ctx, i, r, m, n));
            bad += all("messages fitted to states", fits, seed + 3, messages, (i, r, m, n) -> fits(ctx, i, r, m, n));
            var blank = factory(messages.getFirst(), FramesFactory.getGCRF(), true);
            var drivers = Stream.concat(blank.getOrbitalParametersDrivers().getDrivers().stream(), blank.getNonKeplerianParametersDrivers().getDrivers().stream()).toList();
            var want = drivers.stream().map(d -> new RustGnssFactory.Parameter(d.getName(), d.getValue(), d.getScale(), d.getMinValue(), d.getMaxValue())).toList();
            var got = IntStream.range(0, ALL).mapToObj(RustGnssFactory::parameter).toList();
            System.out.println((want.equals(got) ? "PASS" : "FAIL") + " names, first values, scales, limits and order of " + want.size() + " parameters");
            if (!want.equals(got)) { bad++; System.out.println("  java " + want + "\n  rust " + got); }
            boolean refused = false;
            try { new JacobianPropagatorConverter(new GNSSPropagatorBuilder<>(factory(messages.getFirst(), FramesFactory.getGCRF(), false)), 1, 10); } catch (OrekitException e) { refused = true; }
            System.out.println((refused ? "PASS" : "FAIL") + " Orekit has no fit with integrated derivatives for navigation satellites");
            if (!refused) bad++;
            if (args.length == 0 && !"false".equals(System.getProperty("speed"))) timing(ctx, GnssParity.random(0, false));
        }
        System.out.println(bad == 0 ? "ALL BIT-IDENTICAL" : bad + " CASES DIFFER");
        System.out.println(RustErrors.compared());
        System.exit(bad == 0 ? 0 : 1);
    }
}
