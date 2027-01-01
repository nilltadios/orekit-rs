package org.orekit.rust;

import java.lang.foreign.Arena;
import java.nio.file.Path;
import java.util.*;
import java.util.function.Function;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.errors.OrekitException;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.propagation.analytical.KeplerianPropagator;
import org.orekit.propagation.sampling.OrekitStepInterpolator;
import org.orekit.rust.RustAttitudes.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares attitudes with their rates and accelerations with Orekit, bit for bit. */
public final class AttitudeParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double RADIUS = Constants.WGS84_EARTH_EQUATORIAL_RADIUS, FLATTENING = Constants.WGS84_EARTH_FLATTENING;
    static long failures = 0;

    /** One law on both sides. */
    record Both(Law rust, AttitudeProvider java) { }

    /** A satellite whose state is known at one date only. */
    record Known(TimeStampedPVCoordinates state) implements PVCoordinatesProvider {
        @Override public TimeStampedPVCoordinates getPVCoordinates(AbsoluteDate date, Frame frame) {
            if (!date.equals(state.getDate())) throw new IllegalArgumentException("asked for another date");
            return frame == GCRF ? state : GCRF.getTransformTo(frame, date).transformPVCoordinates(state);
        }
    }

    static double[] values(AngularCoordinates a) {
        Rotation q = a.getRotation();
        Vector3D o = a.getRotationRate(), d = a.getRotationAcceleration();
        return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3(), o.getX(), o.getY(), o.getZ(), d.getX(), d.getY(), d.getZ()};
    }

    static Vector3D vector(SplittableRandom r) {
        Vector3D[] axes = {Vector3D.PLUS_I, Vector3D.MINUS_I, Vector3D.PLUS_J, Vector3D.MINUS_K, Vector3D.PLUS_K};
        return r.nextInt(3) == 0 ? axes[r.nextInt(5)] : new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5);
    }

    static Rotation rotation(SplittableRandom r) {
        return r.nextInt(4) == 0 ? Rotation.IDENTITY : new Rotation(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5, true);
    }

    static Frame itrf;

    /** States of real orbits, of orbits over a pole or the equator, also those of the Earth, with other forces, and if {@code unknown} without acceleration. */
    static TimeStampedPVCoordinates state(SplittableRandom r, int i, AbsoluteDate date, boolean unknown) {
        TimeStampedPVCoordinates s = PropagationParity.orbit(r, date.shiftedBy(1e7 * r.nextDouble()), Constants.EIGEN5C_EARTH_MU).getPVCoordinates();
        Vector3D p = s.getPosition(), v = s.getVelocity(), a = s.getAcceleration();
        switch (i % 25) {
            case 3 -> p = new Vector3D(p.getX() * 1e-6, p.getY() * 1e-6, Math.copySign(p.getNorm(), p.getZ()));
            case 7 -> p = new Vector3D(p.getX(), p.getY(), p.getZ() * 1e-6);
            case 21, 22 -> {
                var turn = GCRF.getStaticTransformTo(itrf, s.getDate());
                Vector3D f = turn.transformPosition(p);
                double close = Math.pow(10, -4 - 4 * r.nextDouble());
                f = i % 25 == 21 ? new Vector3D(f.getX() * close, f.getY() * close, Math.copySign(f.getNorm(), f.getZ())) : new Vector3D(f.getX(), f.getY(), f.getZ() * close);
                p = turn.getStaticInverse().transformPosition(f);
            }
            case 11, 12, 13 -> a = new Vector3D(1, a, 0.1 * r.nextDouble(), vector(r));
            case 17, 18 -> { if (unknown) a = Vector3D.ZERO; }
            default -> { }
        }
        return new TimeStampedPVCoordinates(s.getDate(), p, v, a);
    }

    static void compare(String name, RustContext ctx, AbsoluteDate date, CelestialBody body, boolean unknown, int laws, int n, Function<SplittableRandom, Both> draw) {
        SplittableRandom r = Seeds.random(name.hashCode());
        long bad = 0, undefined = 0;
        for (int k = 0; k < laws; k++) {
            Both law = draw.apply(r);
            List<AbsoluteDate> dates = new ArrayList<>();
            List<TimeStampedPVCoordinates> states = new ArrayList<>(), bodies = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                TimeStampedPVCoordinates s = state(r, i, date, unknown);
                states.add(s);
                dates.add(s.getDate());
                bodies.add(body == null ? new TimeStampedPVCoordinates(s.getDate(), PVCoordinates.ZERO) : body.getPVCoordinates(s.getDate(), GCRF));
            }
            AngularCoordinates[] got = RustAttitudes.attitudes(ctx, law.rust, RADIUS, FLATTENING, dates, states, bodies);
            for (int i = 0; i < n; i++) {
                double[] a = values(got[i]), b;
                try {
                    b = values(law.java.getAttitude(new Known(states.get(i)), dates.get(i), GCRF).getOrientation());
                } catch (OrekitException e) {
                    b = new double[10];
                    Arrays.fill(b, Double.NaN);
                }
                for (int j = 0; j < 10; j++) if (Double.isNaN(b[j])) undefined++;
                for (int j = 0; j < 10; j++) if (!MathParity.same(a[j], b[j])) {
                    if (bad++ < 3) System.out.printf("  %s, law %d, state %d, value %d: Orekit %s, Rust %s%n", name, k, i, j, b[j], a[j]);
                }
            }
        }
        failures += bad;
        System.out.printf("%-4s %s: %,d values, %,d differ (%,d are not numbers in Orekit, or it throws)%n", bad == 0 ? "PASS" : "FAIL", name, 10L * laws * n, bad, undefined);
    }

    /** Counts and tells differences; {@code java} is null where Orekit throws. */
    static final class Tally {
        final String name;
        long values, bad, undefined;
        Tally(String name) { this.name = name; }
        void add(String what, double[] java, double[] rust) {
            for (int j = 0; j < rust.length; j++) {
                double b = java == null ? Double.NaN : java[j];
                values++;
                if (Double.isNaN(b)) undefined++;
                if (!MathParity.same(rust[j], b) && (bad++ < 3 || ONE >= 0)) System.out.printf("  %s, %s, value %d: Orekit %s, Rust %s%n", name, what, j, b, rust[j]);
            }
        }
        void end(String more) {
            failures += bad;
            System.out.printf("%-4s %s: %,d values, %,d differ (%,d are not numbers in Orekit, or it throws)%s%n", bad == 0 ? "PASS" : "FAIL", name, values, bad, undefined, more);
        }
    }

    static final double[] NOTHING = new double[10];
    static { Arrays.fill(NOTHING, Double.NaN); }

    static double[] java(AttitudeProvider law, PVCoordinatesProvider satellite, AbsoluteDate date) {
        try { return values(law.getAttitude(satellite, date, GCRF).getOrientation()); }
        catch (OrekitException | org.hipparchus.exception.MathRuntimeException e) { return null; }
    }

    static void torqueFree(AbsoluteDate date, int bodies, int n) {
        Tally t = new Tally("without torque");
        SplittableRandom r = Seeds.random(5);
        int failed = 0;
        for (int k = 0; k < bodies; k++) {
            Rotation axes = rotation(r);
            double[] m = r.doubles(3, 0.1, 10).toArray();
            // nearly or quite symmetric, flat, long, and in any order
            switch (r.nextInt(8)) {
                case 0 -> m[1] = m[0];
                case 1 -> m[2] = m[1];
                case 2 -> m[1] = m[0] * (1 + 1e-10 * r.nextDouble());
                case 3 -> m[2] = m[0] * (1 + Math.pow(10, -9 * r.nextDouble()));
                case 4 -> m[r.nextInt(3)] *= 1e-3;
                default -> { }
            }
            boolean left = r.nextInt(5) == 0;
            double size = r.nextInt(3) == 0 ? 2 : 1;
            Vector3D x = axes.applyTo(Vector3D.PLUS_I), y = axes.applyTo(Vector3D.PLUS_J), z = axes.applyTo(left ? Vector3D.MINUS_K : Vector3D.PLUS_K);
            var inertia = new Inertia(new InertiaAxis(m[0], new Vector3D(size, x)), new InertiaAxis(m[1], y), new InertiaAxis(m[2], z));
            double fast = Math.pow(10, -3 + 3 * r.nextDouble());
            Vector3D rate = switch (r.nextInt(6)) {
                // near an axis, the second one being that around which no body turns for long, or exactly there
                case 0 -> new Vector3D(fast, List.of(x, y, z).get(r.nextInt(3)), fast * Math.pow(10, -9 * r.nextDouble()), vector(r));
                case 1 -> new Vector3D(fast, vector(r));
                case 2 -> r.nextInt(4) == 0 ? Vector3D.ZERO : new Vector3D(-fast, List.of(x, y, z).get(r.nextInt(3)));
                default -> new Vector3D(fast * (r.nextDouble() - 0.5), x, fast * (r.nextDouble() - 0.5), y, fast * (r.nextDouble() - 0.5), z);
            };
            var start = new AngularCoordinates(rotation(r), rate, r.nextBoolean() ? Vector3D.ZERO : vector(r));
            List<AbsoluteDate> dates = new ArrayList<>(List.of(date));
            while (dates.size() < n) dates.add(date.shiftedBy((r.nextDouble() - 0.5) * (r.nextInt(3) == 0 ? 1e5 : 10 / fast)));
            TorqueFree law;
            try { law = new TorqueFree(new Attitude(date, GCRF, start), inertia); } catch (OrekitException | org.hipparchus.exception.MathRuntimeException e) { law = null; failed++; }
            AngularCoordinates[] got = RustAttitudes.torqueFree(date, start, inertia, dates);
            for (int i = 0; i < n; i++) t.add("body " + k + ", date " + i, law == null ? null : java(law, null, dates.get(i)), got == null ? NOTHING : values(got[i]));
        }
        t.end(", " + failed + " of " + bodies + " bodies fail in Orekit");
    }

    /** A table like that of a real satellite: turns and jumps, with rates that need not fit. */
    static List<TimeStampedAngularCoordinates> table(SplittableRandom r, AbsoluteDate start, int rows) {
        List<TimeStampedAngularCoordinates> all = new ArrayList<>();
        AbsoluteDate d = start;
        Rotation q = rotation(r);
        for (int i = 0; i < rows; i++) {
            Vector3D rate = r.nextInt(10) == 0 ? Vector3D.ZERO : vector(r).scalarMultiply(0.02);
            all.add(new TimeStampedAngularCoordinates(d, q, rate, r.nextInt(5) == 0 ? Vector3D.ZERO : vector(r).scalarMultiply(1e-4)));
            double step = r.nextInt(4) == 0 ? 30 : 1 + 60 * r.nextDouble();
            d = d.shiftedBy(step);
            q = r.nextInt(12) == 0 ? rotation(r) : new Rotation(new Vector3D(1, rate, 1e-3, vector(r)), step * 0.01, RotationConvention.FRAME_TRANSFORM).applyTo(q);
        }
        return all;
    }

    static void tables(String name, AbsoluteDate date, boolean several, boolean local, int laws, int n) {
        Tally t = new Tally(name);
        SplittableRandom r = Seeds.random(name.hashCode());
        for (int k = 0; k < laws; k++) {
            int samples = r.nextInt(1, 9);
            var filter = AngularDerivativesFilter.values()[r.nextInt(3)];
            LOFType type = LOFType.values()[r.nextInt(LOFType.values().length)];
            List<Table> tables = new ArrayList<>();
            AbsoluteDate at = date.shiftedBy(1e7 * r.nextDouble());
            AbsoluteDate from = at;
            for (int i = several ? r.nextInt(2, 5) : 1; i > 0; i--) {
                List<TimeStampedAngularCoordinates> rows = table(r, at, samples + r.nextInt(30));
                tables.add(new Table(at, rows));
                // with a gap or overlapping
                at = rows.getLast().getDate().shiftedBy(200 * r.nextDouble() - 100);
                if (!at.isAfter(rows.getFirst().getDate())) at = rows.getFirst().getDate().shiftedBy(1);
            }
            Collections.shuffle(tables, Seeds.order(k));
            List<BoundedAttitudeProvider> providers = tables.stream().map(b -> (BoundedAttitudeProvider) (local ? new TabulatedLofOffset(GCRF, type, b.rows(), samples, filter)
                : new TabulatedProvider(GCRF, b.rows(), samples, filter))).toList();
            AttitudeProvider law = several ? new AggregateBoundedAttitudeProvider(providers) : providers.getFirst();
            List<AbsoluteDate> dates = new ArrayList<>();
            List<TimeStampedPVCoordinates> states = new ArrayList<>();
            double span = at.durationFrom(from) + 150;
            for (int i = 0; i < n; i++) {
                List<TimeStampedAngularCoordinates> rows = tables.get(r.nextInt(tables.size())).rows();
                AbsoluteDate d = i % 10 == 0 ? rows.get(r.nextInt(rows.size())).getDate() : from.shiftedBy(-20 + (span + 40) * r.nextDouble());
                TimeStampedPVCoordinates s = state(r, i, date, true);
                dates.add(d);
                states.add(new TimeStampedPVCoordinates(d, s.getPosition(), s.getVelocity(), s.getAcceleration()));
            }
            AngularCoordinates[] got = RustAttitudes.between(tables, samples, filter, local ? Law.local(type, Rotation.IDENTITY) : null, dates, states);
            for (int i = 0; i < n; i++) t.add("table " + k + " with " + samples + " " + filter + ", date " + i, java(law, new Known(states.get(i)), dates.get(i)), values(got[i]));
        }
        t.end("");
    }

    /** A satellite whose states are known at three dates. */
    record Near(List<TimeStampedPVCoordinates> states) implements PVCoordinatesProvider {
        @Override public TimeStampedPVCoordinates getPVCoordinates(AbsoluteDate date, Frame frame) {
            var state = states.stream().filter(s -> s.getDate().equals(date)).findFirst().orElseThrow(() -> new IllegalArgumentException("asked for another date"));
            return frame == GCRF ? state : GCRF.getTransformTo(frame, date).transformPVCoordinates(state);
        }
    }

    static double[] values(PVCoordinates s) {
        Vector3D p = s.getPosition(), v = s.getVelocity(), a = s.getAcceleration();
        return new double[] {p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ(), a.getX(), a.getY(), a.getZ()};
    }

    static void sights(RustContext ctx, AbsoluteDate date, OneAxisEllipsoid earth, CelestialBody sun, boolean steering, int laws, int n) {
        String name = (steering ? "yaw steering" : "yaw compensation") + " where an axis looks";
        Tally t = new Tally(name), points = new Tally("what an axis looks at, " + (steering ? "again" : "with its motion"));
        SplittableRandom r = Seeds.random(name.hashCode());
        for (int k = 0; k < laws; k++) {
            LOFType type = r.nextInt(3) == 0 ? LOFType.values()[r.nextInt(LOFType.values().length)] : LOFType.VVLH;
            double tilt = r.nextInt(3) == 0 ? 3 : 0.4;
            LofOffset l = new LofOffset(GCRF, type, RotationOrder.XYZ, tilt * (r.nextDouble() - 0.5), tilt * (r.nextDouble() - 0.5), 6 * r.nextDouble());
            Vector3D pointing = r.nextInt(3) > 0 ? Vector3D.PLUS_K : vector(r).normalize(), phasing = steering ? vector(r) : null;
            if (steering && Vector3D.crossProduct(Vector3D.PLUS_K, phasing).getNorm() < 1e-3) phasing = Vector3D.PLUS_I;
            var law = new LofOffsetPointing(GCRF, earth, l, pointing);
            AttitudeProvider whole = steering ? new YawSteering(GCRF, law, sun, phasing) : new YawCompensation(GCRF, law);
            List<AbsoluteDate> dates = new ArrayList<>();
            List<List<TimeStampedPVCoordinates>> states = new ArrayList<>();
            List<TimeStampedPVCoordinates> suns = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                Orbit o = PropagationParity.orbit(r, date.shiftedBy(1e7 * r.nextDouble()), Constants.EIGEN5C_EARTH_MU);
                AbsoluteDate d = o.getDate();
                dates.add(d);
                states.add(List.of(o.shiftedBy(new TimeOffset(-1, 900_000_000_000_000_000L)).getPVCoordinates(), o.getPVCoordinates(), o.shiftedBy(new TimeOffset(0, 100_000_000_000_000_000L)).getPVCoordinates()));
                suns.add(sun.getPVCoordinates(d, GCRF));
            }
            Sights got = RustAttitudes.sights(ctx, Law.local(type, l.getOffset()), pointing, phasing, RADIUS, FLATTENING, dates, states, suns);
            for (int i = 0; i < n; i++) {
                var satellite = new Near(states.get(i));
                double[] point;
                try { point = values(law.getTargetPV(satellite, dates.get(i), GCRF)); } catch (OrekitException e) { point = null; }
                points.add("law " + k + ", state " + i, point, values(got.targets()[i]));
                t.add("law " + k + ", state " + i, java(whole, satellite, dates.get(i)), values(got.attitudes()[i]));
            }
        }
        points.end("");
        t.end("");
    }

    /** Lets the test see when the laws change. */
    static final class ShownSwitcher extends AttitudesSwitcher { TimeSpanMap<AttitudeProvider> laws() { return getActivated(); } }
    static final class Shown extends AttitudesSequence { TimeSpanMap<AttitudeProvider> laws() { return getActivated(); } }


    /** With -Dcase=7 only that sequence. */
    static final int ONE = Integer.getInteger("case", -1);

    /** How often the detectors of a sequence may be asked. Usual ones ask some thousand times. */
    static final int CALLS = 300_000;

    /** The same detector, which fails when a search does not end. */
    static org.orekit.propagation.events.EventDetector limited(org.orekit.propagation.events.EventDetector d, int[] calls) {
        var inner = d.getEventFunction();
        var counting = new org.orekit.propagation.events.functions.EventFunction() {
            @Override public double value(org.orekit.propagation.SpacecraftState s) {
                if (++calls[0] > CALLS) throw new OrekitException(org.orekit.errors.OrekitMessages.INTERNAL_ERROR, "a search without end at " + s.getDate() + " with " + inner.value(s));
                return inner.value(s);
            }
            @Override public <T extends org.hipparchus.CalculusFieldElement<T>> T value(org.orekit.propagation.FieldSpacecraftState<T> s) { return inner.value(s); }
            @Override public boolean dependsOnTimeOnly() { return inner.dependsOnTimeOnly(); }
            @Override public boolean dependsOnMainVariablesOnly() { return inner.dependsOnMainVariablesOnly(); }
        };
        return new org.orekit.propagation.events.DetectorModifier() {
            @Override public org.orekit.propagation.events.EventDetector getDetector() { return d; }
            @Override public org.orekit.propagation.events.functions.EventFunction getEventFunction() { return counting; }
            // a filter wants to be told of itself
            @Override public org.orekit.propagation.events.handlers.EventHandler getHandler() {
                var h = d.getHandler();
                return new org.orekit.propagation.events.handlers.EventHandler() {
                    @Override public org.hipparchus.ode.events.Action eventOccurred(org.orekit.propagation.SpacecraftState s, org.orekit.propagation.events.EventDetector x, boolean increasing) { return h.eventOccurred(s, d, increasing); }
                    @Override public org.orekit.propagation.SpacecraftState resetState(org.orekit.propagation.events.EventDetector x, org.orekit.propagation.SpacecraftState s) { return h.resetState(d, s); }
                };
            }
        };
    }

    static void sequences(RustContext ctx, RustEphemeris planets, OneAxisEllipsoid earth, boolean atOnce, int cases, int n) throws Exception {
        Tally t = new Tally("laws that follow each other" + (atOnce ? " at once" : ""));
        List<String> kinds = EventParity.common();
        int failed = 0, refused = 0, attitude = 0, turns = 0, backward = 0, endless = 0, unlike = 0;
        // in some more all laws change at the same event, the second time from the first law to itself
        int all = cases + (atOnce ? 40 : 0);
        for (int k = 0; k < all; k++) {
            if (ONE >= 0 && k != ONE) continue;
            SplittableRandom r = Seeds.random((atOnce ? 100000 : 1000) + (k < cases ? k : 1_000_000 + k - cases));
            var satellite = EventParity.satellite(r, EventParity.Motion.KEPLER, null, EventParity.epoch);
            List<EventParity.Satellite> others = List.of(EventParity.satellite(r, EventParity.Motion.KEPLER, satellite, EventParity.epoch));
            AbsoluteDate from = EventParity.epoch.shiftedBy(43200.25 * r.nextInt(3)), to = from.shiftedBy((r.nextBoolean() ? 1 : -1) * (r.nextInt(3) == 0 ? 30000 : 12345.678));
            boolean back = to.isBefore(from);
            List<Both> laws = new ArrayList<>();
            for (int i = r.nextInt(2, 5); i > 0; i--) laws.add(switch (r.nextInt(5)) {
                case 0 -> { var m = new AngularCoordinates(rotation(r), vector(r).scalarMultiply(1e-3), Vector3D.ZERO); yield new Both(Law.fixedRate(from, m), new FixedRate(new Attitude(from, GCRF, m))); }
                case 1 -> new Both(Law.towards(Target.CENTRE), new BodyCenterPointing(GCRF, earth));
                case 2 -> new Both(Law.towards(Target.NADIR), new NadirPointing(GCRF, earth));
                default -> { LOFType type = LOFType.values()[r.nextInt(LOFType.values().length)]; LofOffset l = offset(type, r); yield new Both(Law.local(type, l.getOffset()), l); }
            });
            var slow = new Shown();
            var quick = new ShownSwitcher();
            AttitudeProvider sequence = atOnce ? quick : slow;
            List<RustAttitudes.Switch> switches = new ArrayList<>();
            int count = r.nextInt(1, 5), first = r.nextInt(laws.size());
            List<String> chosen = new ArrayList<>();
            EventParity.Asked a = null;
            // of the added ones, those without end take less time
            int[] calls = {k < cases ? 0 : CALLS - 30_000};
            while (switches.size() < count) {
                if (k < cases || a == null) do a = EventParity.asked(r, satellite, others, from, to, kinds.get(r.nextInt(kinds.size()))); while (EventParity.attitude(a.both().java().apply(new org.orekit.propagation.events.handlers.ContinueOnEvent())));
                // often from the law that the switch before leads to, so that something happens
                int one = switches.isEmpty() || k >= cases && switches.size() == 1 ? first : r.nextInt(3) == 0 ? r.nextInt(laws.size()) : back ? switches.getLast().past() : switches.getLast().future();
                int other = r.nextInt(12) == 0 || k >= cases && switches.size() == 1 ? one : (one + r.nextInt(1, laws.size())) % laws.size(), past = back ? other : one, future = back ? one : other;
                chosen.add(a.kind());
                boolean up = r.nextInt(4) > 0, down = !up || r.nextBoolean();
                // it may also stop the propagation
                var detector = limited(EventParity.recording(a, 0, new ArrayList<>(), new boolean[1]), calls);
                double duration = r.nextInt(12) == 0 ? detector.getThreshold() : Math.max(detector.getThreshold(), r.nextInt(5) == 0 ? 3000 * r.nextDouble() : 1 + 300 * r.nextDouble());
                var filter = AngularDerivativesFilter.values()[r.nextInt(3)];
                if (atOnce) quick.addSwitchingCondition(laws.get(past).java, laws.get(future).java, detector, up, down, null);
                else slow.addSwitchingCondition(laws.get(past).java, laws.get(future).java, detector, up, down, duration, filter, null);
                switches.add(atOnce ? RustAttitudes.Switch.atOnce(a.rust(), up, down, past, future) : new RustAttitudes.Switch(a.rust(), up, down, past, future, duration, filter));
            }
            if (atOnce) quick.resetActiveProvider(laws.get(first).java); else slow.resetActiveProvider(laws.get(first).java);
            String error = null, reason = null;
            try { new KeplerianPropagator(satellite.orbit(), sequence, EventParity.MU).propagate(from, to); }
            catch (OrekitException | org.orekit.errors.OrekitIllegalArgumentException | org.orekit.errors.OrekitInternalError | org.hipparchus.exception.MathRuntimeException e) { error = EventParity.reasons(e); reason = RustErrors.line(e); }
            if (calls[0] > CALLS) { endless++; System.out.println("INFO sequence " + k + " does not end in Orekit: " + chosen + ", " + error); continue; }
            // as in EventParity: Orekit cannot compute the motion of the nadir for some orbits, which is needed in Orekit only
            if (error != null && error.contains("is larger than the maximum (0)")) { refused++; continue; }
            if (error != null) failed++;
            if (back) backward++;
            List<AbsoluteDate> dates = new ArrayList<>(List.of(from, to));
            var spans = atOnce ? quick.laws() : slow.laws();
            for (var s = spans.getFirstSpan().next(); error == null && s != null && dates.size() < n; s = s.next()) {
                turns++;
                // at the borders of a transition and inside of it
                dates.addAll(List.of(s.getStart(), s.getStart().shiftedBy(1e-18), s.getStart().shiftedBy(-1e-18), s.getStart().shiftedBy(1e-9), s.getStart().shiftedBy(-1e-9), s.getStart().shiftedBy(s.getEnd().isInfinite() ? 100 : r.nextDouble() * s.getEnd().durationFrom(s.getStart()))));
            }
            while (dates.size() < n + 4) dates.add(from.shiftedBy((1.2 * r.nextDouble() - 0.1) * to.durationFrom(from)));
            if (ONE >= 0) {
                System.out.println(satellite.orbit() + " " + satellite.orbit().getDate());
                System.out.println(from + " to " + to + ", first law " + first + ", detectors " + chosen + ", " + error);
                for (var s : switches) System.out.println("  law " + s.past() + " to " + s.future() + (s.onIncrease() ? " up" : "") + (s.onDecrease() ? " down" : "") + " in " + s.duration() + " s with " + s.filter() + ", threshold " + s.detector().threshold());
                for (var s = spans.getFirstSpan(); s != null; s = s.next()) System.out.println("  from " + s.getStart() + " " + s.getData());
                for (Both b : laws) System.out.println("  law " + b.java);
            }
            AngularCoordinates[] got;
            try (Arena arena = Arena.ofConfined(); var m = EventParity.Models.of(ctx, arena, List.of(satellite)); var o = EventParity.Models.of(ctx, arena, others)) {
                got = RustAttitudes.sequence(new RustEvents.Scene(ctx, earth, planets).with(o.fleet()), m.fleet(), from, to, laws.stream().map(Both::rust).toList(), first, switches, dates);
                String other = got == null && reason != null ? RustErrors.difference(reason, RustErrors.noted(ctx).get(0)) : null;
                if (other != null && unlike++ < 5) System.out.println("sequence " + k + ": " + other);
            } catch (IllegalArgumentException e) {
                if (chosen.stream().noneMatch(List.of("one direction", "enabled", "not", "and", "or")::contains)) throw e;
                attitude++;
                continue;
            }
            for (int i = 0; i < dates.size(); i++) t.add("sequence " + k + (back ? " backward" : "") + ", date " + i, error != null ? null : java(sequence, satellite.orbit(), dates.get(i)), got == null ? NOTHING : values(got[i]));
        }
        t.end(", " + all + " sequences (" + backward + " backward) with " + turns + " changes, " + failed + " fail in Orekit, " + refused + " left out, " + attitude + " refused by Rust for events of the attitude inside of a filter, " + endless + " without end");
        failures += unlike;
        System.out.println((unlike == 0 ? "PASS" : "FAIL") + " sequences: " + unlike + " other errors, " + RustErrors.compared());
    }

    static LofOffset offset(LOFType type, SplittableRandom r) {
        return r.nextInt(3) == 0 ? new LofOffset(GCRF, type)
            : new LofOffset(GCRF, type, RotationOrder.values()[r.nextInt(12)], r.nextDouble() * 6 - 3, r.nextDouble() * 6 - 3, r.nextDouble() * 6 - 3);
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1000;
        Path data = Setup.orekitData();
        AbsoluteDate date = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        itrf = new Frame(GCRF, new ExactEarth(false), "exact ITRF");
        var earth = new OneAxisEllipsoid(RADIUS, FLATTENING, itrf);
        CelestialBody sun = CelestialBodyFactory.getSun(), moon = CelestialBodyFactory.getMoon();
        LOFType[] types = LOFType.values();
        try (RustContext ctx = new RustContext(data)) {
            compare("constant rate and acceleration", ctx, date, null, true, 20, n, r -> {
                boolean still = r.nextInt(4) == 0, steady = r.nextInt(2) == 0;
                var motion = new AngularCoordinates(rotation(r), still ? Vector3D.ZERO : vector(r).scalarMultiply(1e-3), steady ? Vector3D.ZERO : vector(r).scalarMultiply(1e-9));
                AbsoluteDate start = date.shiftedBy(1e7 * r.nextDouble());
                return new Both(Law.fixedRate(start, motion), new FixedRate(new Attitude(start, GCRF, motion)));
            });
            int[] next = {0};
            compare(types.length + " local orbital frames", ctx, date, null, true, 2 * types.length, n, r -> {
                LOFType type = types[next[0]++ % types.length];
                LofOffset l = offset(type, r);
                return new Both(Law.local(type, l.getOffset()), l);
            });
            compare("spin about an axis", ctx, date, null, true, 20, n, r -> {
                LOFType type = types[r.nextInt(types.length)];
                LofOffset l = offset(type, r);
                AbsoluteDate start = date.shiftedBy(1e7 * r.nextDouble());
                Vector3D axis = vector(r);
                double rate = r.nextDouble() - 0.5;
                return new Both(Law.spinning(Law.local(type, l.getOffset()), start, axis, rate), new SpinStabilized(l, start, axis, rate));
            });
            for (int kind = 0; kind < 3; kind++) {
                int k = kind;
                String name = List.of("a point on the ground", "the centre of the Earth", "the nadir").get(kind);
                record Pair(Target rust, GroundPointing java) { }
                Function<SplittableRandom, Pair> target = r -> switch (k) {
                    case 0 -> {
                        Vector3D p = earth.transform(new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6 * r.nextDouble() - 3, 3000 * r.nextDouble()));
                        yield new Pair(Target.point(p), new TargetPointing(GCRF, itrf, p));
                    }
                    case 1 -> new Pair(Target.CENTRE, new BodyCenterPointing(GCRF, earth));
                    default -> new Pair(Target.NADIR, new NadirPointing(GCRF, earth));
                };
                compare("towards " + name, ctx, date, null, k < 2, k == 0 ? 10 : 4, n, r -> { Pair t = target.apply(r); return new Both(Law.towards(t.rust), t.java); });
                compare("yaw compensation towards " + name, ctx, date, null, k < 2, k == 0 ? 10 : 4, n, r -> {
                    Pair t = target.apply(r);
                    return new Both(Law.compensated(t.rust), new YawCompensation(GCRF, t.java));
                });
                compare("yaw steering towards " + name, ctx, date, sun, k < 2, k == 0 ? 10 : 4, n, r -> {
                    Pair t = target.apply(r);
                    Vector3D phasing = r.nextInt(2) == 0 ? Vector3D.PLUS_I : new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5);
                    return new Both(Law.steered(t.rust, phasing), new YawSteering(GCRF, t.java, sun, phasing));
                });
            }
            for (CelestialBody body : List.of(sun, moon)) compare("towards the " + body.getName(), ctx, date, body, true, 10, n, r -> {
                Vector3D sky = vector(r), pointing = vector(r), phasing = pointing.orthogonal();
                return new Both(Law.celestial(sky, pointing, phasing), new CelestialBodyPointed(GCRF, body, sky, pointing, phasing));
            });
            PredefinedTarget[] all = PredefinedTarget.values();
            int[] pair = {0};
            compare("pairs of directions", ctx, date, sun, true, all.length * (all.length - 1), n / 2, r -> {
                int i = pair[0] / (all.length - 1), j = pair[0]++ % (all.length - 1);
                PredefinedTarget a = all[i], b = all[j < i ? j : j + 1];
                Vector3D first = vector(r), second = first.orthogonal();
                if (r.nextInt(2) == 0) second = new Vector3D(1, second, r.nextDouble() - 0.5, first);
                return new Both(Law.aligned(first, a, second, b), new AlignedAndConstrained(first, a, second, b, GCRF, sun, earth));
            });
            torqueFree(date, n / 2, 40);
            tables("between those of a table", date, false, false, 40, n / 2);
            tables("between offsets from local axes", date, false, true, 40, n / 2);
            tables("by several tables", date, true, false, 40, n / 2);
            tables("by several tables of offsets", date, true, true, 20, n / 2);
            sights(ctx, date, earth, sun, false, 20, n / 2);
            sights(ctx, date, earth, sun, true, 20, n / 2);
            EventParity.frames();
            EventParity.epoch = date;
            try (RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), java.util.EnumSet.allOf(RustEphemeris.Body.class), date.shiftedBy(-20 * 86400), date.shiftedBy(20 * 86400))) { for (boolean atOnce : new boolean[] {false, true}) sequences(ctx, planets, earth, atOnce, n / 2, 40); }
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
