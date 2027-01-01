package org.orekit.rust;

import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.estimation.iod.*;
import org.orekit.estimation.measurements.*;
import org.orekit.frames.*;
import org.orekit.orbits.*;
import org.orekit.rust.RustInitialOrbit.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares first orbits from three observations with Orekit, bit for bit. */
public final class InitialOrbitParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double MU = Constants.EIGEN5C_EARTH_MU;

    private static RustContext context;
    /** Why Orekit finds no orbit for the last case, or {@code null} if it says nothing about it. */
    private static RuntimeException thrown;

    /** Whether the error of the last case, for which neither side finds an orbit, is another one in Rust. */
    private static long error(String about) {
        String difference = null;
        if (thrown != null) difference = RustErrors.difference(thrown, context, "", false);
        else if (RustErrors.last(context, "") instanceof RustErrors.Error e) difference = "Orekit finds no orbit, Rust: " + e;
        if (difference != null) System.out.println("  " + about + ": " + difference);
        return difference == null ? 0 : 1;
    }

    static double[] orekit(Three t) {
        AbsoluteDate[] d = t.dates();
        Vector3D[] s = t.seen(), o = t.observers();
        double[] out = new double[10];
        Arrays.fill(out, Double.NaN);
        thrown = null;
        try {
            Orbit orbit = switch (t.method()) {
                case LAMBERT -> new IodLambert(MU).estimate(GCRF, t.posigrade(), t.revolutions(), s[0], d[0], s[1], d[1]);
                case GIBBS -> new IodGibbs(MU).estimate(GCRF, s[0], d[0], s[1], d[1], s[2], d[2]);
                case HERRICK_GIBBS -> new IodHerrickGibbs(MU).estimate(GCRF, s[0], d[0], s[1], d[1], s[2], d[2]);
                case LAPLACE -> new IodLaplace(MU).estimate(GCRF, new PVCoordinates(o[0], o[1], o[2]), d[0], s[0], d[1], s[1], d[2], s[2]);
                case GAUSS -> new IodGauss(MU).estimate(GCRF, o[0], d[0], s[0], o[1], d[1], s[1], o[2], d[2], s[2]);
                case GOODING -> {
                    var gooding = new IodGooding(MU);
                    Orbit found = gooding.estimate(GCRF, o[0], o[1], o[2], s[0], d[0], s[1], d[1], s[2], d[2], IodGooding.defaultRangeGuesses(GCRF, MU, d[0], d[1], d[2]), t.revolutions(), t.posigrade());
                    out[6] = gooding.getRange1();
                    out[7] = gooding.getRange2();
                    out[8] = gooding.getRange3();
                    out[9] = gooding.getIterationCount();
                    yield found;
                }
            };
            if (orbit != null) System.arraycopy(PropagationParity.values(orbit.getPVCoordinates()), 0, out, 0, 6);
        } catch (RuntimeException e) { thrown = e; }
        return out;
    }

    private static long report(String what, double[][] want, double[][] got) {
        long bad = 0, none = 0;
        for (int i = 0; i < want.length; i++) {
            if (Double.isNaN(want[i][0])) none++;
            for (int j = 0; j < want[i].length; j++) if (!MathParity.same(want[i][j], got[i][j]) && bad++ < 5) System.out.printf("  %s %d, value %d: Orekit %s, Rust %s%n", what, i, j, want[i][j], got[i][j]);
        }
        System.out.printf("%-4s %s: %,d orbits, %,d values differ (no orbit in %,d)%n", bad == 0 ? "PASS" : "FAIL", what, want.length, bad, none);
        return bad;
    }

    /** Position and velocity, or no numbers where Orekit finds no orbit. */
    private static double[] found(java.util.function.Supplier<Orbit> orbit) {
        double[] none = new double[6];
        Arrays.fill(none, Double.NaN);
        try {
            thrown = null;
            Orbit o = orbit.get();
            return o == null ? none : Arrays.copyOf(PropagationParity.values(o.getPVCoordinates()), 6);
        } catch (RuntimeException e) { thrown = e; return none; }
    }

    /** From measurements: angles seen by stations, and positions with and without velocities. */
    private static long measured(int n, AbsoluteDate start) throws Throwable {
        SplittableRandom r = Seeds.random(311);
        var satellite = new ObservableSatellite(0);
        long bad = 0;
        try (var world = new FrameTreeParity.World(Setup.orekitData(), start, start.shiftedBy(86400)); RustFrameTree tree = new RustFrameTree(world.context(IERSConventions.IERS_2010, false))) {
            var known = world.earth();
            Frame itrf = world.exact.get(FramesFactory.getITRF(IERSConventions.IERS_2010, true));
            int gcrf = RustFrameTree.GCRF, earth = known.stream().filter(k -> k.orekit() == itrf).findFirst().orElseThrow().in(tree).rust();
            int eme = known.stream().filter(k -> k.orekit().getName().equals("EME2000")).findFirst().orElseThrow().in(tree).rust();
            var shape = new OneAxisEllipsoid(Constants.WGS84_EARTH_EQUATORIAL_RADIUS, Constants.WGS84_EARTH_FLATTENING, itrf);
            Method[] methods = {Method.LAPLACE, Method.GAUSS, Method.GOODING};
            for (Method method : methods) for (boolean horizontal : new boolean[] {true, false}) {
                double[][] want = new double[n][], got = new double[n][];
                for (int i = 0; i < n; i++) {
                    var point = new GeodeticPoint(Math.asin(2 * r.nextDouble() - 1), 6.28 * r.nextDouble() - 3.14, 4000 * r.nextDouble());
                    var station = new GroundStation(new TopocentricFrame(shape, point, "station " + i));
                    int here = tree.station(earth, shape.getEquatorialRadius(), shape.getFlattening(), point, "station " + method + horizontal + i);
                    // where measurements take the station to be, which rounds its place once more
                    int stands = tree.station(earth, shape.getEquatorialRadius(), shape.getFlattening(), station.getOffsetGeodeticPoint(start), "offset " + method + horizontal + i);
                    AbsoluteDate middle = start.shiftedBy(1e6 * r.nextDouble());
                    // a satellite that passes above the station
                    var up = station.getBaseFrame().getPVCoordinates(middle, GCRF);
                    Vector3D p = up.getPosition().normalize().scalarMultiply(7e6 + 2e7 * r.nextDouble()).add(ManeuverParity.vector(r).normalize().scalarMultiply(3e5));
                    Vector3D v = p.crossProduct(ManeuverParity.vector(r)).normalize().scalarMultiply(Math.sqrt(MU / p.getNorm()));
                    var orbit = new CartesianOrbit(new PVCoordinates(p, v), GCRF, middle, MU);
                    double arc = orbit.getKeplerianPeriod() * 0.02 * (0.1 + r.nextDouble());
                    List<AbsoluteDate> dates = List.of(middle.shiftedBy(-arc), middle, middle.shiftedBy(arc * (0.5 + r.nextDouble())));
                    double[][] angles = new double[3][];
                    for (int k = 0; k < 3; k++) {
                        Vector3D seen = orbit.shiftedBy(dates.get(k).durationFrom(middle)).getPosition();
                        if (horizontal) {
                            var at = station.getBaseFrame().getTrackingCoordinates(seen, GCRF, dates.get(k));
                            angles[k] = new double[] {at.getAzimuth(), at.getElevation()};
                        } else {
                            Vector3D direction = GCRF.getStaticTransformTo(FramesFactory.getEME2000(), dates.get(k)).transformVector(seen.subtract(station.getBaseFrame().getPosition(dates.get(k), GCRF)));
                            angles[k] = new double[] {direction.getAlpha(), direction.getDelta()};
                        }
                    }
                    double[] sigma = {1e-5, 1e-5}, weight = {1, 1};
                    var a = new AngularAzEl[3];
                    var b = new AngularRaDec[3];
                    for (int k = 0; k < 3; k++) if (horizontal) a[k] = new AngularAzEl(station, dates.get(k), angles[k], sigma, weight, satellite); else b[k] = new AngularRaDec(station, FramesFactory.getEME2000(), dates.get(k), angles[k], sigma, weight, satellite);
                    int way = method == Method.GOODING ? i % 3 : 0;
                    boolean posigrade = way != 1 || r.nextBoolean();
                    want[i] = found(() -> switch (method) {
                        case LAPLACE -> horizontal ? new IodLaplace(MU).estimate(GCRF, a[0], a[1], a[2]) : new IodLaplace(MU).estimate(GCRF, b[0], b[1], b[2]);
                        case GAUSS -> horizontal ? new IodGauss(MU).estimate(GCRF, a[0], a[1], a[2]) : new IodGauss(MU).estimate(GCRF, b[0], b[1], b[2]);
                        default -> {
                            var usual = IodGooding.defaultRangeGuesses(GCRF, MU, dates.get(0), dates.get(1), dates.get(2));
                            yield way == 0 ? horizontal ? new IodGooding(MU).estimate(GCRF, a[0], a[1], a[2]) : new IodGooding(MU).estimate(GCRF, b[0], b[1], b[2])
                                : way == 1 ? horizontal ? new IodGooding(MU).estimate(GCRF, a[0], a[1], a[2], 0, posigrade) : new IodGooding(MU).estimate(GCRF, b[0], b[1], b[2], 0, posigrade)
                                : horizontal ? new IodGooding(MU).estimate(GCRF, a[0], a[1], a[2], usual) : new IodGooding(MU).estimate(GCRF, b[0], b[1], b[2], usual);
                        }
                    });
                    double[][] sights = tree.sights(horizontal ? here : eme, horizontal, stands, gcrf, dates, angles);
                    var seen = Arrays.stream(sights).map(s -> new Vector3D(s[0], s[1], s[2])).toArray(Vector3D[]::new);
                    double[] m = sights[1];
                    var observers = method == Method.LAPLACE ? new Vector3D[] {new Vector3D(m[6], m[7], m[8]), new Vector3D(m[9], m[10], m[11]), new Vector3D(m[12], m[13], m[14])}
                        : Arrays.stream(sights).map(s -> new Vector3D(s[3], s[4], s[5])).toArray(Vector3D[]::new);
                    got[i] = Arrays.copyOf(RustInitialOrbit.find(MU, List.of(new Three(method, dates.toArray(AbsoluteDate[]::new), seen, observers, 0, posigrade)))[0], 6);
                    if (Double.isNaN(want[i][0]) && Double.isNaN(got[i][0])) bad += error(method + " " + i);
                }
                bad += report(method + (horizontal ? " by azimuth and elevation" : " by right ascension and declination"), want, got);
            }
        }
        for (Method method : List.of(Method.GIBBS, Method.HERRICK_GIBBS, Method.LAMBERT)) {
            double[][] want = new double[n][], got = new double[n][];
            for (int i = 0; i < n; i++) {
                var orbit = PropagationParity.orbit(r, start, MU);
                double arc = orbit.getKeplerianPeriod() * (method == Method.HERRICK_GIBBS ? 0.01 : 0.1) * (0.5 + r.nextDouble());
                AbsoluteDate[] dates = {start.shiftedBy(-arc), start, start.shiftedBy(arc)};
                var p = new PositionMeasurement[3];
                var v = new PVMeasurement[3];
                for (int k = 0; k < 3; k++) {
                    var there = orbit.shiftedBy(dates[k].durationFrom(start)).getPVCoordinates();
                    p[k] = new PositionMeasurement(dates[k], there.getPosition(), 1, 1, satellite);
                    v[k] = new PVMeasurement(dates[k], there.getPosition(), there.getVelocity(), 1, 1e-3, 1, satellite);
                }
                boolean fast = i % 2 == 0;
                want[i] = found(() -> switch (method) {
                    case GIBBS -> fast ? new IodGibbs(MU).estimate(GCRF, v[0], v[1], v[2]) : new IodGibbs(MU).estimate(GCRF, p[0], p[1], p[2]);
                    case HERRICK_GIBBS -> fast ? new IodHerrickGibbs(MU).estimate(GCRF, v[0], v[1], v[2]) : new IodHerrickGibbs(MU).estimate(GCRF, p[0], p[1], p[2]);
                    default -> fast ? new IodLambert(MU).estimate(GCRF, true, 0, v[0], v[1]) : new IodLambert(MU).estimate(GCRF, true, 0, p[0], p[1]);
                });
                var seen = Arrays.stream(p).map(PositionMeasurement::getPosition).toArray(Vector3D[]::new);
                got[i] = Arrays.copyOf(RustInitialOrbit.find(MU, List.of(new Three(method, dates, seen, seen, 0, true)))[0], 6);
                if (Double.isNaN(want[i][0]) && Double.isNaN(got[i][0])) bad += error(method + " " + i);
            }
            bad += report(method + " by measured positions", want, got);
        }
        return bad;
    }

    private static <T extends CalculusFieldElement<T>> long withDerivatives(FieldKind<T> kind, int n, AbsoluteDate start) {
        SplittableRandom r = Seeds.random(312 + kind.code);
        double[][] want = new double[n][], got = new double[n][], x = new double[n][12 * kind.size];
        AbsoluteDate[][] dates = new AbsoluteDate[n][];
        long bad = 0;
        for (int i = 0; i < n; i++) {
            var orbit = PropagationParity.orbit(r, start, MU);
            double arc = orbit.getKeplerianPeriod() * 0.02 * r.nextDouble();
            dates[i] = new AbsoluteDate[] {start.shiftedBy(-arc), start, i % 50 == 9 ? start : start.shiftedBy(arc * (0.3 + r.nextDouble()))};
            for (int j = 0; j < x[i].length; j++) x[i][j] = 1e3 * (r.nextDouble() - 0.5);
            for (int k = 0; k < 3; k++) {
                x[i][k * kind.size] = i % 50 == 9 ? 0 : 0.1 * (r.nextDouble() - 0.5);
                double[] p = orbit.shiftedBy(dates[i][k].durationFrom(start)).getPosition().add(ManeuverParity.vector(r).scalarMultiply(i % 20 == 3 ? 1e6 : 10)).toArray();
                for (int c = 0; c < 3; c++) x[i][(3 + 3 * k + c) * kind.size] = p[c];
            }
            var in = new FieldCoordinateCases.Numbers<>(kind, x[i]);
            var out = new FieldCoordinateCases.Results<>(kind);
            List<FieldAbsoluteDate<T>> d = new ArrayList<>();
            for (int k = 0; k < 3; k++) d.add(new FieldAbsoluteDate<>(kind.field, dates[i][k]).shiftedBy(in.next()));
            FieldVector3D<T> a = in.vector(), b = in.vector(), c = in.vector();
            thrown = null;
            out.orNothing(3, () -> { try { out.vector(new IodHerrickGibbs(MU).estimate(GCRF, a, d.get(0), b, d.get(1), c, d.get(2)).getPVCoordinates().getVelocity()); } catch (RuntimeException e) { thrown = e; throw e; } });
            want[i] = out.row(3);
            got[i] = RustInitialOrbit.herrickGibbs(MU, kind, new AbsoluteDate[][] {dates[i]}, new double[][] {x[i]})[0];
            if (thrown != null) bad += error(kind.name + " " + i);
        }
        return bad + report("HERRICK_GIBBS with derivatives, " + kind.name, want, got);
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20_000;
        context = new RustContext(Setup.orekitData());
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        long failures = 0;
        for (Method method : Method.values()) {
            SplittableRandom r = Seeds.random(method.ordinal());
            List<Three> all = new ArrayList<>();
            List<PVCoordinates> truth = new ArrayList<>();
            for (int i = 0; i < n; i++) {
                AbsoluteDate middle = start.shiftedBy(1e6 * r.nextDouble());
                CartesianOrbit orbit = PropagationParity.orbit(r, middle, MU);
                double period = orbit.getKeplerianPeriod();
                // Gibbs wants wide arcs, the others short ones, Gooding both
                double arc = period * (method == Method.LAMBERT ? (i % 2 == 0 ? 1 : 6) * r.nextDouble() : method == Method.GIBBS ? 0.02 + 0.4 * r.nextDouble() : method == Method.GOODING ? Math.pow(10, -2.5 * r.nextDouble()) * (i % 5 == 0 ? 3 : 0.5) : 0.02 * r.nextDouble());
                AbsoluteDate[] dates = {middle.shiftedBy(-arc * (0.3 + r.nextDouble())), middle, middle.shiftedBy(arc * (0.3 + r.nextDouble()))};
                // an observer that turns with the Earth, below the satellite; some are elsewhere, and some observations are bad
                Vector3D up = i % 7 == 0 ? new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5) : orbit.getPosition().add(new Vector3D(3e6 * (r.nextDouble() - 0.5), 3e6 * (r.nextDouble() - 0.5), 3e6 * (r.nextDouble() - 0.5)));
                Vector3D site = up.normalize().scalarMultiply(6.37e6 + 4000 * r.nextDouble()), spin = new Vector3D(0, 0, 7.292115e-5);
                Vector3D[] seen = new Vector3D[3], observers = new Vector3D[3];
                double noise = i % 3 == 0 ? 0 : Math.pow(10, -2 - 5 * r.nextDouble());
                for (int k = 0; k < 3; k++) {
                    double angle = spin.getZ() * dates[k].durationFrom(middle);
                    observers[k] = new org.hipparchus.geometry.euclidean.threed.Rotation(Vector3D.PLUS_K, angle, org.hipparchus.geometry.euclidean.threed.RotationConvention.VECTOR_OPERATOR).applyTo(site);
                    Vector3D p = orbit.shiftedBy(dates[k].durationFrom(middle)).getPosition();
                    seen[k] = method.ordinal() < 2 || method == Method.LAMBERT ? p : p.subtract(observers[k]).normalize();
                    seen[k] = seen[k].add(new Vector3D(noise * seen[k].getNorm(), new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5)));
                }
                // positions in the centre or on one line, sights in one plane, and an observer that sees the satellite along his own way
                if (i % 200 == 13) seen[r.nextInt(3)] = Vector3D.ZERO;
                if (i % 200 == 57) seen[1] = seen[0].scalarMultiply(1 - 3 * r.nextInt(2));
                if (i % 200 == 101) seen[2] = seen[0].add(seen[1]).scalarMultiply(0.5);
                if (Seeds.ODD) for (int k = 0; k < 3; k++) { seen[k] = Seeds.odd(r, seen[k]); observers[k] = Seeds.odd(r, observers[k]); }
                if (method == Method.LAPLACE) observers = new Vector3D[] {site, spin.crossProduct(site), spin.crossProduct(spin.crossProduct(site))};
                if (i % 100 == 99) dates[2] = dates[1];
                if (method == Method.LAMBERT && i % 50 == 7) { var other = dates[0]; dates[0] = dates[1]; dates[1] = other; }
                int turns = (int) (dates[method == Method.LAMBERT ? 1 : 2].durationFrom(dates[0]) / period);
                if (method == Method.LAMBERT && i % 3 == 0 && turns > 0) turns--;
                all.add(new Three(method, dates, seen, observers, i % 10 == 3 ? turns + 1 : turns, orbit.getPVCoordinates().getMomentum().getZ() > 0 ^ i % 10 == 4));
                truth.add(orbit.getPVCoordinates());
            }
            double[][] got = new double[n][];
            long bad = 0, none = 0, close = 0;
            for (int i = 0; i < n; i++) {
                double[] want = orekit(all.get(i));
                got[i] = RustInitialOrbit.find(MU, all.subList(i, i + 1))[0];
                if (Double.isNaN(want[0]) && Double.isNaN(got[i][0])) bad += error(method + " " + i);
                if (Double.isNaN(want[0])) none++;
                else if (new Vector3D(want[3], want[4], want[5]).distance(truth.get(i).getVelocity()) < 0.02 * truth.get(i).getVelocity().getNorm()) close++;
                for (int j = 0; j < (Double.isNaN(want[0]) ? 6 : 10); j++) {
                    double x = want[j], y = got[i][j];
                    if (Double.doubleToLongBits(x) != Double.doubleToLongBits(y) && bad++ < 5) System.out.printf("  %s %d, value %d: Orekit %s, Rust %s%n", method, i, j, x, y);
                }
            }
            System.out.printf("%-4s %s: %,d orbits, %,d values differ (no orbit in %,d, velocity within 2%% in %,d)%n", bad == 0 ? "PASS" : "FAIL", method, n, bad, none, close);
            failures += bad;
        }
        System.out.println("     " + RustErrors.compared());
        failures += measured(Math.max(n / 40, 20), start);
        for (FieldKind<?> kind : FieldOrbitParity.kinds()) failures += withDerivatives(kind, Math.max(n / 10, 20), start);
        System.out.println("     " + RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
