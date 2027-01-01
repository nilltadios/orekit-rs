package org.orekit.rust;

import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.Callable;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.linear.*;
import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
import org.orekit.attitudes.FrameAlignedProvider;
import org.orekit.bodies.*;
import org.orekit.frames.Frame;
import org.orekit.orbits.cr3bp.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.numerical.NumericalPropagator;
import org.orekit.propagation.numerical.cr3bp.*;
import org.orekit.propagation.sampling.*;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustThreeBody.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares the circular restricted three-body problem with Orekit, bit for bit: systems, potential, motion, halo and Lyapunov orbits, multiple shooting. */
public final class ThreeBodyParity {
    record Both(CR3BPSystem orekit, RustThreeBody rust, Center larger, Center smaller) { }
    /** One case of a comparison: what it is about, and the numbers of both sides. */
    record Case(String about, double[] orekit, double[] rust) { }

    static final RustThreeBody.Steps FINE = steps(1e-4, 1e16, 1e-14, 3e-14), COARSE = steps(1e-4, 0.1, 1e-4, 0);

    static RustThreeBody.Steps steps(double min, double max, double absolute, double relative) {
        double[] a = new double[7], r = new double[7];
        Arrays.fill(a, absolute);
        Arrays.fill(r, relative);
        return new RustThreeBody.Steps(min, max, a, r);
    }

    static double[] flat(Object... parts) {
        return Arrays.stream(parts).flatMapToDouble(p -> switch (p) {
            case double[] a -> Arrays.stream(a);
            case Vector3D v -> Arrays.stream(v.toArray());
            case PVCoordinates pv -> Arrays.stream(flat(pv.getPosition(), pv.getVelocity()));
            case Orbit o -> Arrays.stream(flat(o.pv(), o.period()));
            case Double d -> Arrays.stream(new double[] {d});
            default -> throw new IllegalArgumentException(p.toString());
        }).toArray();
    }

    /** What is wrong is a number too: 1 if a side refuses. */
    static double[] orRefusal(Callable<double[]> call) {
        try { return call.call(); } catch (org.hipparchus.exception.MathRuntimeException | org.orekit.errors.OrekitException | ArrayIndexOutOfBoundsException | NegativeArraySizeException | Unsolved e) {
            if (ForceParity.ONE >= 0) e.printStackTrace(System.out);
            return new double[] {1};
        } catch (Exception e) { throw new IllegalStateException(e); }
    }

    /** A case where both sides may refuse, whose errors are compared too. */
    static Case both(String about, Callable<double[]> orekit, Callable<double[]> rust) {
        Throwable[] why = {null};
        double[] want = orRefusal(() -> { try { return orekit.call(); } catch (Exception e) { why[0] = e; throw e; } });
        double[] got = orRefusal(() -> { try { return rust.call(); } catch (Unsolved e) { if (why[0] != null && RustErrors.failed(why[0])[0] != 1) return new double[] {2}; throw e; } });
        return new Case(about, want, got);
    }

    static void compare(String name, List<Case> cases) {
        double[][] rust = cases.stream().map(Case::rust).toArray(double[][]::new);
        long bad = 0, refused = 0;
        String first = "";
        for (Case c : cases) {
            if (c.orekit.length == 1) refused++;
            boolean same = c.orekit.length == c.rust.length;
            for (int j = 0; j < c.orekit.length; j++) if (!same || Double.doubleToLongBits(c.orekit[j]) != Double.doubleToLongBits(c.rust[j])) {
                if (bad++ == 0) first = " " + c.about + (same ? " value " + j + " java=" + c.orekit[j] + " rust=" + c.rust[j] : " refused by one side only");
            }
        }
        BodyFramesParity.report(name + (refused > 0 ? ", refused " + refused : ""), rust.length, bad, first);
    }

    static NumericalPropagator propagator(CR3BPSystem system, RustThreeBody.Steps s) {
        var p = new NumericalPropagator(new DormandPrince853Integrator(s.min(), s.max(), s.absolute(), s.relative()), new FrameAlignedProvider(system.getRotatingFrame()));
        p.setOrbitParamsType(null);
        p.setIgnoreCentralAttraction(true);
        p.addForceModel(new CR3BPForceModel(system));
        return p;
    }

    static SpacecraftState state(CR3BPSystem system, AbsoluteDate date, PVCoordinates pv) { return new SpacecraftState(new AbsolutePVCoordinates(system.getRotatingFrame(), date, pv)); }

    /** A time as it is between two dates; a short one can change once more when it becomes a date again. */
    static double rounded(double time) {
        double between = AbsoluteDate.ARBITRARY_EPOCH.shiftedBy(time).durationFrom(AbsoluteDate.ARBITRARY_EPOCH);
        return between == time ? time : rounded(between);
    }

    static double[] numbers(SpacecraftState s, STMEquations stm) {
        return flat(s.getPosition(), s.getVelocity(), s.getMass(), stm == null ? new double[36] : s.getAdditionalState(stm.getName()));
    }

    /** Motion over a time, with the states at some times inside. */
    static Case motion(Both b, RustThreeBody.Steps steps, boolean partials, PVCoordinates pv, double mass, double time, double[] times) {
        AbsoluteDate date = AbsoluteDate.ARBITRARY_EPOCH;
        Callable<double[]> orekit = () -> {
            var p = propagator(b.orekit, steps);
            var stm = partials ? new STMEquations(b.orekit) : null;
            SpacecraftState start = state(b.orekit, date, pv).withMass(mass);
            if (partials) { p.addAdditionalDerivativesProvider(stm); start = stm.setInitialPhi(start); }
            p.setInitialState(start);
            List<double[]> sampled = new ArrayList<>();
            p.getMultiplexer().add(new OrekitStepHandler() {
                int next;
                @Override public void handleStep(OrekitStepInterpolator i) {
                    while (next < times.length && Math.abs(times[next]) <= Math.abs(i.getCurrentState().getDate().durationFrom(date))) sampled.add(numbers(i.getInterpolatedState(date.shiftedBy(times[next++])), stm));
                }
            });
            SpacecraftState end = p.propagate(date.shiftedBy(time));
            return flat(numbers(end, stm), end.getAbsPVA().getAcceleration(), flat(sampled.toArray()));
        };
        Callable<double[]> rust = () -> {
            Motion m = b.rust.propagate(steps, partials, false, start(pv, mass), time, times);
            return flat(partials ? m.state() : Arrays.copyOf(Arrays.copyOf(m.state(), 7), 43), Arrays.copyOfRange(m.slope(), 3, 6), flat((Object[]) m.sampled()));
        };
        return both(pv + " for " + time, orekit, rust);
    }

    static double[] start(PVCoordinates pv, double mass) { return RustThreeBody.withTransition(pv, mass); }

    /** A corrected orbit, and the ways onto its manifolds after about one period. */
    static Case corrected(Both b, LagrangianPoints point, Guess kind, double size, double stretch, boolean manifolds) {
        Orbit guess = b.rust.guess(point, kind, size, 0, 0);
        Orbit from = new Orbit(guess.pv(), guess.period() * stretch);
        Callable<double[]> orekit = () -> {
            LibrationOrbit o = kind == Guess.LYAPUNOV ? new LyapunovOrbit(b.orekit, from.pv(), from.period()) : new HaloOrbit(b.orekit, from.pv(), from.period());
            o.applyDifferentialCorrection();
            if (!manifolds) return flat(o.getInitialPV(), o.getOrbitalPeriod());
            var p = propagator(b.orekit, COARSE);
            var stm = new STMEquations(b.orekit);
            p.addAdditionalDerivativesProvider(stm);
            p.setInitialState(stm.setInitialPhi(state(b.orekit, AbsoluteDate.ARBITRARY_EPOCH, o.getInitialPV())));
            SpacecraftState end = p.propagate(AbsoluteDate.ARBITRARY_EPOCH.shiftedBy(o.getOrbitalPeriod()));
            return flat(o.getInitialPV(), o.getOrbitalPeriod(), o.getManifolds(end, false), o.getManifolds(end, true));
        };
        Callable<double[]> rust = () -> {
            Orbit o = b.rust.correct(kind == Guess.LYAPUNOV, from);
            if (!manifolds) return flat(o);
            double[] end = b.rust.propagate(COARSE, true, false, start(o.pv(), 1000), o.period()).state();
            return flat(o, b.rust.manifold(end, false), b.rust.manifold(end, true));
        };
        return both(point + " " + kind + " " + size + " in " + b.orekit.getName(), orekit, rust);
    }

    /** Arcs of a halo orbit that are moved until they join, with small changes wanted for some components. */
    static Case shooting(Both b, int arcs, double size, List<Constraint> fixed, List<Constraint> changes, boolean closed, double noise, RustThreeBody.Steps steps, SplittableRandom r) {
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(r.nextDouble());
        Orbit orbit = b.rust.guess(LagrangianPoints.L2, Guess.SOUTHERN_HALO, size, 0, 0);
        List<TimeStampedPVCoordinates> patches = new ArrayList<>();
        for (int i = 0; i <= arcs; i++) {
            double t = orbit.period() * i / arcs;
            PVCoordinates pv = b.rust.guess(LagrangianPoints.L2, Guess.SOUTHERN_HALO, size, t, 0).pv();
            Vector3D shift = new Vector3D(noise * r.nextDouble(), ShapesParity.unit(r));
            patches.add(new TimeStampedPVCoordinates(date.shiftedBy(t), i == 0 ? pv.getPosition() : pv.getPosition().add(shift), pv.getVelocity()));
        }
        List<Constraint> wanted = changes.stream().map(c -> new Constraint(c.patch(), c.component(), flat(patches.get(c.patch()))[c.component()] + c.value())).toList();
        Callable<double[]> orekit = () -> {
            List<SpacecraftState> guess = new ArrayList<>();
            for (var p : patches) guess.add(state(b.orekit, p.getDate(), new PVCoordinates(p.getPosition(), p.getVelocity())));
            List<NumericalPropagator> propagators = new ArrayList<>();
            List<STMEquations> stms = new ArrayList<>();
            for (int i = 0; i < arcs; i++) {
                propagators.add(propagator(b.orekit, steps));
                stms.add(new STMEquations(b.orekit));
                propagators.get(i).addAdditionalDerivativesProvider(stms.get(i));
            }
            var shooter = new CR3BPMultipleShooter(guess, propagators, stms, 1e-10, 4);
            shooter.setClosedOrbitConstraint(closed);
            for (Constraint c : fixed) shooter.setPatchPointComponentFreedom(c.patch(), c.component(), false);
            for (Constraint c : wanted) shooter.addConstraint(c.patch(), c.component(), c.value());
            return result(shooter.compute().stream().map(s -> new TimeStampedPVCoordinates(s.getDate(), s.getPosition(), s.getVelocity())).toList(), date);
        };
        Callable<double[]> rust = () -> result(b.rust.shoot(patches, Collections.nCopies(arcs, steps), fixed, wanted, closed, 1e-10, 4), date);
        return both(arcs + " arcs, " + fixed.size() + " fixed, " + wanted.size() + " wanted, closed " + closed, orekit, rust);
    }

    static double[] result(List<TimeStampedPVCoordinates> patches, AbsoluteDate from) {
        double[] all = flat(patches.stream().map(p -> (Object) flat((double) p.getDate().getAttoSeconds(), p.getDate().durationFrom(from), p)).toArray());
        // if the last equations are singular, Orekit returns states that are not numbers; before that it throws
        return Arrays.stream(all).anyMatch(Double::isNaN) ? new double[] {1} : all;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 6000;
        Path data = Setup.orekitData();
        SplittableRandom r = Seeds.random(29);
        TimeScale tdb = TimeScalesFactory.getTDB();
        List<Case> cases = new ArrayList<>();

        List<Both> usual = new ArrayList<>();
        for (int year : new int[] {2000, 1987, 2024}) {
            AbsoluteDate date = new AbsoluteDate(year, 6, 1, tdb);
            CR3BPSystem[] systems = {CR3BPFactory.getEarthMoonCR3BP(), CR3BPFactory.getSunEarthCR3BP(date, tdb), CR3BPFactory.getSunJupiterCR3BP(date, tdb)};
            for (Pair p : Pair.values()) {
                CR3BPSystem s = systems[p.ordinal()];
                var rust = new RustThreeBody(s.getPrimary().getGM(), s.getSecondary().getGM() / (s.getSecondary().getGM() + s.getPrimary().getGM()), RustThreeBody.distance(p, year));
                usual.add(new Both(s, rust, p == Pair.EARTH_MOON ? Center.EARTH : Center.SUN, switch (p) { case EARTH_MOON -> Center.MOON; case SUN_EARTH -> Center.EARTH_MOON; default -> Center.JUPITER; }));
            }
        }
        List<Both> systems = new ArrayList<>(usual);
        CelestialBody sun = CelestialBodyFactory.getSun(), jupiter = CelestialBodyFactory.getJupiter();
        int bad = 0;
        for (int i = 0; i < n; i++) {
            double mu = 0.5 * Math.pow(10, -7 * r.nextDouble()), distance = Math.pow(10, 7 + 5 * r.nextDouble());
            CR3BPSystem orekit = null;
            RustThreeBody rust = null;
            Throwable why = null;
            // there is no mass ratio like these
            if (i % 50 == 49) mu = List.of(-mu, 1 + mu, 0.0, 1.0, Double.NaN, 0.5 + mu).get(r.nextInt(6));
            try { orekit = new CR3BPSystem(sun, jupiter, distance, mu); } catch (org.hipparchus.exception.MathRuntimeException e) { why = e; }
            try { rust = new RustThreeBody(sun.getGM(), mu, distance); } catch (Unsolved e) { if (why != null && RustErrors.failed(why)[0] != 1) bad++; }
            if (orekit != null && rust != null) systems.add(new Both(orekit, rust, Center.SUN, Center.JUPITER));
            else cases.add(new Case("mass ratio " + mu, orekit == null ? new double[1] : new double[22], rust == null ? new double[1] : new double[22]));
        }
        for (Both b : systems) {
            CR3BPSystem s = b.orekit;
            double[] points = flat(Arrays.stream(LagrangianPoints.values()).map(s::getLPosition).toArray());
            cases.add(new Case("mass ratio " + s.getMassRatio(), flat(s.getMassRatio(), s.getDdim(), s.getVdim(), s.getTdim(), points, s.getGamma(LagrangianPoints.L1), s.getGamma(LagrangianPoints.L2),
                s.getGamma(LagrangianPoints.L3)), b.rust.values));
        }
        if (bad > 0) cases.add(new Case(bad + " other errors", new double[1], new double[2]));
        compare("systems and Lagrange points", cases);

        cases.clear();
        int[] order = {0, 1, 3, 6, 2, 4, 5, 7, 8, 9};
        for (int i = 0; i < 4 * n; i++) {
            Both b = systems.get(r.nextInt(systems.size()));
            double[] p = new Vector3D(Math.pow(10, 4 * r.nextDouble() - 3), ShapesParity.unit(r)).toArray();
            if (i % 5 == 0) p[r.nextInt(3)] = r.nextBoolean() ? 0.0 : -0.0;
            if (i % 7 == 0) p[0] += r.nextBoolean() ? -b.rust.massRatio() : 1 - b.rust.massRatio();
            Vector3D at = new Vector3D(p);
            double[] u = new CR3BPForceModel(b.orekit).getPotential(state(b.orekit, AbsoluteDate.J2000_EPOCH, new PVCoordinates(at, Vector3D.ZERO))).getAllDerivatives();
            cases.add(new Case(at.toString(), Arrays.stream(order).mapToDouble(k -> u[k]).toArray(), b.rust.potential(List.of(at))[0]));
        }
        compare("potential with its derivatives", cases);

        cases.clear();
        for (int i = 0; i < 4 * n; i++) {
            Both b = systems.get(r.nextInt(i % 2 == 0 ? usual.size() : systems.size()));
            var point = i % 3 == 0 ? LagrangianPoints.L2 : LagrangianPoints.L1;
            var series = new RichardsonExpansion(b.orekit, point);
            double size = b.orekit.getDdim() * b.orekit.getGamma(point) * 0.6 * r.nextDouble(), time = i % 4 == 0 ? 0 : 20 * (r.nextDouble() - 0.5), phase = i % 4 < 2 ? 0 : 6 * r.nextDouble();
            Guess kind = Guess.values()[i % 3];
            PVCoordinates pv = kind == Guess.LYAPUNOV ? series.computeLyapunovFirstGuess(size, time, phase)
                : series.computeHaloFirstGuess(size, kind == Guess.NORTHERN_HALO ? LibrationOrbitFamily.NORTHERN : LibrationOrbitFamily.SOUTHERN, time, phase);
            double period = kind == Guess.LYAPUNOV ? series.getLyapunovOrbitalPeriod(size) : series.getHaloOrbitalPeriod(size);
            cases.add(new Case(point + " " + kind + " " + size, flat(pv, period), flat(b.rust.guess(point, kind, size, time, phase))));
        }
        compare("first guesses by Richardson's series", cases);

        cases.clear();
        AbsoluteDate from = new AbsoluteDate(1995, 1, 1, tdb), to = new AbsoluteDate(2030, 1, 1, tdb);
        try (RustEphemeris ephemeris = new RustEphemeris(Setup.ephemeris(data), EnumSet.allOf(RustEphemeris.Body.class), from, to)) {
            Center[] centers = Center.values();
            for (int i = 0; i < n; i++) {
                Both b = usual.get(i % 3);
                BodyFrame f = new BodyFrame(centers[r.nextInt(centers.length)], Axes.values()[r.nextInt(3)]);
                PVCoordinates pv = new PVCoordinates(new Vector3D(1.2 * r.nextDouble(), ShapesParity.unit(r)), new Vector3D(r.nextDouble(), ShapesParity.unit(r)));
                AbsoluteDate start = from.shiftedBy(1e8 + 8e8 * r.nextDouble());
                double time = i % 4 == 0 ? 0 : 2 * (r.nextDouble() - 0.5);
                Frame frame = BodyFramesParity.frame(f);
                var apv = b.orekit.getRealAPV(new AbsolutePVCoordinates(b.orekit.getRotatingFrame(), start.shiftedBy(time), pv), start, frame);
                // Orekit counts the time from the difference of two dates
                AbsoluteDate at = start.shiftedBy(start.shiftedBy(time).durationFrom(start) * b.rust.values[3] / (2 * Math.PI));
                cases.add(new Case(start + " in " + f, flat(apv.getPVCoordinates(), apv.getAcceleration(), at.durationFrom(apv.getDate())), flat(b.rust.real(ephemeris, b.larger, b.smaller, f, List.of(at), List.of(pv))[0], 0.0)));
            }
        }
        compare("states in real frames", cases);

        cases.clear();
        for (int i = 0; i < 4 * n + 4000; i++) {
            // small whole numbers give repeated and vanishing eigenvalues
            boolean whole = i % 3 == 0;
            double[][] m = new double[6][6];
            for (int j = 0; j < 6; j++) for (int k = 0; k < 6; k++) {
                m[j][k] = whole ? r.nextInt(-2, 3) : (r.nextDouble() - 0.5) * (i % 3 == 1 ? 1 : Math.pow(10, 6 * r.nextDouble()));
                if (i % 5 == 0 && k < j - i / 5 % 3 || i % 7 == 0 && r.nextInt(3) == 0) m[j][k] = 0;
                if (i % 11 == 0 && k < j) m[j][k] = m[k][j];
            }
            // cycles, for which the steps get stuck without a special shift, and repeated pairs of complex eigenvalues
            if (i % 8 == 4) {
                double scale = 3 * r.nextDouble();
                for (int j = 0; j < 6; j++) for (int k = 0; k < 6; k++) m[j][k] = k == (j + 5) % 6 ? scale : 0;
            } else if (i % 8 == 6) {
                double x = r.nextDouble(), y = r.nextDouble();
                for (int j = 0; j < 6; j++) for (int k = 0; k < 6; k++) m[j][k] = j / 2 == k / 2 ? (j == k ? x : j < k ? y : -y) : k < 4 && j < k ? m[j][k] : 0;
            }
            // few entries of very different sizes, which can need more than thirty steps, or have no end
            if (i >= 4 * n) for (double[] row : m) for (int k = 0; k < 6; k++) row[k] = r.nextInt(3) == 0 ? (r.nextBoolean() ? 1 : -1) * Math.pow(10, 8 * r.nextInt(-1, 2)) : 0;
            cases.add(both(Arrays.deepToString(m), () -> {
                var e = new EigenDecompositionNonSymmetric(new Array2DRowRealMatrix(m));
                return IntStream.range(0, 42).mapToObj(k -> k < 6 ? e.getEigenvalue(k) : e.getEigenvector(k / 6 - 1).getEntry(k % 6)).flatMapToDouble(c -> DoubleStream.of(c.getRealPart(), c.getImaginaryPart())).toArray();
            }, () -> RustThreeBody.eigen(flat((Object[]) m))));
        }
        compare("eigenvalues and eigenvectors", cases);

        List<Callable<Case>> motions = new ArrayList<>(), orbits = new ArrayList<>(), shots = new ArrayList<>();
        for (int i = 0; i < Math.max(12, n / 20); i++) {
            Both b = i % 2 == 0 ? usual.get(i % 9) : systems.get(r.nextInt(systems.size()));
            PVCoordinates pv = new PVCoordinates(new Vector3D(0.4 + 0.9 * r.nextDouble(), ShapesParity.unit(r)), new Vector3D(r.nextDouble(), ShapesParity.unit(r)));
            double time = (i % 3 == 0 ? -1 : 1) * 4 * r.nextDouble(), mass = i % 5 == 0 ? 1000 : 1 + 5000 * r.nextDouble();
            double[] times = r.doubles(5).map(x -> x * time).boxed().sorted(Comparator.comparing(Math::abs)).mapToDouble(ThreeBodyParity::rounded).toArray();
            RustThreeBody.Steps s = i % 4 == 0 ? COARSE : steps(1e-12, 0.1 + r.nextDouble(), Math.pow(10, -5 - 8 * r.nextDouble()), i % 4 == 1 ? 0 : 1e-12);
            boolean partials = i % 5 < 3;
            motions.add(() -> motion(b, s, partials, pv, mass, rounded(time), times));
        }
        for (int i = 0; i < Math.max(24, n / 100); i++) {
            Both b = usual.get(i % 9);
            var point = r.nextInt(3) == 0 ? LagrangianPoints.L2 : LagrangianPoints.L1;
            double size = b.orekit.getDdim() * b.orekit.getGamma(point) * (0.02 + 0.3 * r.nextDouble()), stretch = i % 6 == 5 ? 0.3 : 1;
            Guess kind = Guess.values()[i % 4 == 3 ? 2 : i % 2];
            orbits.add(() -> corrected(b, point, kind, size, stretch, kind != Guess.LYAPUNOV));
        }
        for (int i = 0; i < Math.max(24, n / 40); i++) {
            Both b = usual.get(i % 6);
            // more than ten arcs make matrices that Hipparchus keeps in blocks
            int arcs = i % 16 == 7 ? 16 : i % 8 == 7 ? 11 : 1 + i % 4, k = i;
            boolean closed = i % 3 == 0;
            List<Constraint> fixed = new ArrayList<>(), wanted = new ArrayList<>();
            if (i % 2 == 0) for (int c : new int[] {1, 3, 5}) fixed.add(new Constraint(0, c, 0));
            if (i % 5 == 4) fixed.add(new Constraint(arcs, r.nextInt(6), 0));
            if (i % 4 > 1) for (int j = 0; j < 1 + i % 3; j++) wanted.add(new Constraint(r.nextInt(arcs + 1), r.nextInt(6), 1e-3 * r.nextDouble()));
            if (i % 16 == 7) for (int j = 0; j < 14; j++) wanted.add(new Constraint(1 + j % arcs, j % 3, 1e-3 * r.nextDouble()));
            double size = b.orekit.getDdim() * b.orekit.getGamma(LagrangianPoints.L2) * (0.05 + 0.3 * r.nextDouble());
            SplittableRandom own = r.split();
            shots.add(() -> shooting(b, arcs, size, fixed, wanted, closed, 1e-4, k % 7 == 0 ? COARSE : FINE, own));
        }
        for (var part : List.of(Map.entry("motion with and without derivatives", motions), Map.entry("corrected orbits and their manifolds", orbits), Map.entry("multiple shooting", shots))) {
            compare(part.getKey(), part.getValue().parallelStream().map(c -> { try { return c.call(); } catch (Exception e) { throw new IllegalStateException(e); } }).toList());
        }
        System.out.println(RustErrors.compared());
        System.out.println(BodyFramesParity.failures == 0 ? "ALL BIT-IDENTICAL" : BodyFramesParity.failures + " VALUES DIFFER");
        System.exit(BodyFramesParity.failures == 0 ? 0 : 1);
    }
}
