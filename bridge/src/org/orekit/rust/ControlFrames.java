package org.orekit.rust;

import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.control.indirect.adjoint.*;
import org.orekit.forces.ForceModel;
import org.orekit.forces.gravity.*;
import org.orekit.forces.inertia.InertialForces;
import org.orekit.frames.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.rust.ControlParity.*;
import org.orekit.rust.FrameTreeParity.Pair;
import org.orekit.rust.RustBodyFrames.*;
import org.orekit.rust.RustControl.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.*;

import static org.orekit.rust.ControlParity.*;

/** Absolute coordinates in the frames of celestial bodies and in frames with independent translation and rotation. */
final class ControlFrames {
    private ControlFrames() { }

    static Pair bodyFrame(World w, RustFrameTree tree, Center center, Axes axes) {
        BodyFrame f = new BodyFrame(center, axes);
        return new Pair(BodyFramesParity.frame(f), tree.body(w.planets, f));
    }

    record Pull(ForceModel model, CartesianAdjointEquationTerm term, Term rust) { }

    static List<Pull> forces(World w, RustFrameTree tree, SplittableRandom r, int mask, Pair reference, Pair axes, double mu) {
        List<Pull> all = new ArrayList<>();
        if ((mask & 1) != 0) all.add(new Pull(new InertialForces(reference.orekit()), new CartesianAdjointInertialTerm(reference.orekit()), Term.inertial(reference.rust())));
        if ((mask & 2) != 0) {
            Center center = r.nextBoolean() ? Center.MOON : Center.EARTH;
            var b = BodyFramesParity.body(center);
            int origin = bodyFrame(w, tree, center, Axes.ICRF).rust();
            all.add(new Pull(new SingleBodyAbsoluteAttraction(b), new CartesianAdjointSingleBodyTerm(b.getGM(), b), Term.single(origin, b.getGM())));
        }
        if ((mask & 4) != 0) {
            var b = BodyFramesParity.body(Center.SUN);
            int origin = bodyFrame(w, tree, Center.SUN, Axes.ICRF).rust();
            all.add(new Pull(new ThirdBodyAttraction(b), new CartesianAdjointThirdBodyTerm(b.getGM(), b), Term.third(origin, b.getGM())));
        }
        if ((mask & 8) != 0) {
            double j2 = (r.nextDouble() - 0.5) * 0.01, radius = PartialsParity.RADIUS;
            all.add(new Pull(new J2OnlyPerturbation(mu, radius, j2, axes.orekit()), new CartesianAdjointJ2Term(mu, radius, j2, axes.orekit()),
                Term.zonal(axes.rust(), mu, radius, j2)));
        }
        if ((mask & 16) != 0) all.add(new Pull(new NewtonianAttraction(mu), new CartesianAdjointKeplerianTerm(mu), Term.kepler(mu)));
        if (all.size() > 1 && r.nextBoolean()) Collections.reverse(all);
        return all;
    }

    static double[] expected(CartesianAdjointDerivativesProvider provider, List<Pull> pulls, Frame frame, AbsoluteDate date, double[] y) {
        var pv = new AbsolutePVCoordinates(frame, date, new Vector3D(y[0], y[1], y[2]), new Vector3D(y[3], y[4], y[5]));
        double[] adjoint = Arrays.copyOfRange(y, 7, 7 + provider.getDimension());
        var state = new SpacecraftState(pv).withMass(y[6]).addAdditionalData(NAME, adjoint);
        var push = provider.combinedDerivatives(state);
        var cost = provider.getCost();
        Vector3D a = Vector3D.ZERO;
        double h = y[7] * y[3] + y[8] * y[4] + y[9] * y[5];
        for (Pull pull : pulls) {
            a = a.add(pull.model.acceleration(state, pull.model.getParameters()));
            h += pull.term.getHamiltonianContribution(date, y, adjoint, frame);
        }
        if (adjoint.length == 7) h -= y[13] * cost.getMassFlowRateFactor() * cost.getThrustAccelerationVector(adjoint, y[6]).getNorm() * y[6];
        double[] want = new double[16], main = push.getMainStateDerivativesIncrements();
        System.arraycopy(y, 3, want, 0, 3);
        System.arraycopy(a.toArray(), 0, want, 3, 3);
        for (int i = 3; i <= 6; i++) want[i] += main[i];
        System.arraycopy(push.getAdditionalDerivatives(), 0, want, 7, adjoint.length);
        want[14] = h + cost.getHamiltonianContribution(adjoint, y[6]);
        want[15] = provider.evaluateHamiltonian(state);
        return want;
    }

    /** All subsets of the five terms. The free-motion comparison concentrates on the sixteen without Kepler. */
    static long compare(World w, int n, boolean free) {
        SplittableRandom r = Seeds.random(free ? 702 : 701);
        long bad = 0, states = 0, refused = 0;
        try (var tree = new RustFrameTree(w.ctx)) {
            Pair earth = new Pair(GCRF, 0), moon = bodyFrame(w, tree, Center.MOON, Axes.FIXED);
            Pair icrf = bodyFrame(w, tree, Center.SOLAR_SYSTEM_BARYCENTER, Axes.ICRF);
            Pair lunar = bodyFrame(w, tree, Center.MOON, Axes.EQUATOR);
            // a frame that is pushed but does not turn: its derivatives by the velocity are zeros of both signs
            var push = new Transform(w.date, new Transform(w.date, new PVCoordinates(new Vector3D(1e6, -2e6, 3e6), new Vector3D(10, 20, -30), new Vector3D(0.3, 5, 2))),
                new Transform(w.date, new Rotation(-0.8393496829895287, -0.02622599140206483, -0.41278704469196154, -0.3527196659882081, false)));
            Pair pushed = new Pair(new UpdatableFrame(GCRF, push, "pushed", false), tree.fixed(earth.rust(), push, "pushed", false));
            for (int mask = 0; mask < (free ? 16 : 32); mask++) {
                for (Kind kind : Kind.values()) {
                    int i = mask + kind.ordinal();
                    Pair other = FrameTreeParity.hang(r, tree, free ? lunar : earth, w.date, "moving " + i);
                    Pair frame = switch (i % 5) { case 0 -> earth; case 1 -> moon; case 2 -> lunar; default -> other; };
                    boolean still = mask == 1 && kind.ordinal() % 2 == 0;
                    if (still) frame = pushed;
                    Pair axes = switch (i % 3) { case 0 -> other; case 1 -> moon; default -> earth; };
                    Settings s = settings(w, FORCES.get(0), kind, r, (i % 3) == 0);
                    var cost = new Setting(w, FORCES.get(0), s).provider().buildAdditionalDerivativesProvider().getCost();
                    var pulls = forces(w, tree, r, mask, i % 2 == 0 ? icrf : earth, axes, s.mu());
                    var provider = new CartesianAdjointDerivativesProvider(cost, pulls.stream().map(Pull::term).toArray(CartesianAdjointEquationTerm[]::new));
                    List<double[]> input = new ArrayList<>();
                    List<AbsoluteDate> dates = new ArrayList<>();
                    for (int k = 0; k < n; k++) {
                        double[] y = draw(w, s, r, k, 1).state();
                        if (k == 0) Arrays.fill(y, 3, 6, 0.0);
                        if (k == 1 || still && k % 2 == 1) Arrays.fill(y, 7, 10, 0.0);
                        if (k == 2) Arrays.fill(y, 0, 3, 0.0);
                        if (k == 3) Arrays.fill(y, 10, 13, 0.0);
                        input.add(y);
                        dates.add(w.date.shiftedBy((k % 2 == 0 ? -1 : 1) * 1e6 * r.nextDouble()));
                    }
                    var result = RustControl.equations(tree, frame.rust(), s, pulls.stream().map(Pull::rust).toList(), dates, input);
                    var reasons = new RustErrors.Reasons();
                    for (int k = 0; k < n; k++) {
                        double[] want;
                        try { want = expected(provider, pulls, frame.orekit(), dates.get(k), input.get(k)); }
                        catch (org.hipparchus.exception.MathRuntimeException e) {
                            if (e.getSpecifier() != org.hipparchus.geometry.LocalizedGeometryFormats.CANNOT_NORMALIZE_A_ZERO_NORM_VECTOR) throw e;
                            reasons.add(k, e);
                            want = new double[16];
                            Arrays.fill(want, Double.NaN);
                            refused++;
                        }
                        Equation row = result.get(k);
                        double[] got = Arrays.copyOf(row.rates(), 16);
                        got[14] = row.hamiltonian();
                        got[15] = row.providerHamiltonian();
                        for (int j = 0; j < want.length; j++) if (differ(want[j], got[j])) {
                            if (bad++ < 4 || VERBOSE) System.out.printf("  mask %d %s %s state %d [%d] %s != %s%n", mask, kind, frame.orekit(), k, j, want[j], got[j]);
                        }
                        states++;
                    }
                    bad += reasons.compare("mask " + mask + " " + kind + " state", w.ctx);
                }
            }
            // A body-fixed frame may be the frame of the state, but never the inertial reference.
            RuntimeException refusal = null;
            try { new CartesianAdjointInertialTerm(moon.orekit()); bad++; } catch (org.orekit.errors.OrekitIllegalArgumentException expected) { refusal = expected; }
            Settings s = settings(w, FORCES.get(0), Kind.FUEL, r, false);
            try { RustControl.equations(tree, 0, s, List.of(Term.inertial(moon.rust())), List.of(w.date), List.of(new double[14])); bad++; }
            catch (IllegalArgumentException expected) {
                String difference = refusal == null ? null : RustErrors.difference(refusal, w.ctx, true);
                if (difference != null) { bad++; System.out.println("  a turning reference: " + difference); }
            }
        }
        System.out.printf("%s %s adjoint equations and Hamiltonians, %,d states, %,d refused, %,d differ%n", bad == 0 ? "PASS" : "FAIL", free ? "free motion" : "frame", states, refused, bad);
        return bad;
    }
}
