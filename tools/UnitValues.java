import org.hipparchus.analysis.differentiation.Gradient;
import org.hipparchus.analysis.differentiation.UnivariateDerivative2;
import org.hipparchus.geometry.euclidean.threed.FieldVector3D;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.special.elliptic.carlson.CarlsonEllipticIntegral;
import org.hipparchus.util.Binary64;
import org.hipparchus.util.FastMath;
import org.hipparchus.util.MathArrays;
import org.orekit.forces.gravity.Relativity;
import org.orekit.forces.radiation.IsotropicRadiationSingleCoefficient;
import org.orekit.frames.FramesFactory;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.orbits.FieldCartesianOrbit;
import org.orekit.propagation.FieldSpacecraftState;
import org.orekit.propagation.SpacecraftState;
import org.orekit.propagation.semianalytical.dsst.utilities.hansen.HansenThirdBodyLinear;
import org.orekit.time.AbsoluteDate;
import org.orekit.time.FieldAbsoluteDate;
import org.orekit.utils.FieldPVCoordinates;
import org.orekit.utils.PVCoordinates;

/** Values of Orekit and Hipparchus in the unit tests of the library, where the order of the operations decides about the last bit: tools/unit-values.sh */
public class UnitValues {
    static void print(String name, double... values) {
        StringBuilder text = new StringBuilder(name);
        for (double v : values) text.append(String.format(" 0x%016x", Double.doubleToRawLongBits(v)));
        System.out.println(text);
    }

    static Gradient[] row(int first, double x, double y, double z) {
        return new Gradient[] { Gradient.variable(7, first, x), Gradient.variable(7, first + 1, y), Gradient.variable(7, first + 2, z) };
    }

    /** A number that changes with every bit of these values. */
    static String hash(java.util.stream.DoubleStream values) {
        return String.format(" 0x%016x", values.mapToLong(Double::doubleToRawLongBits).reduce(0, (h, v) -> h * 6364136223846793005L + v));
    }

    /** The tables of the functions, entry by entry. */
    static void tables() {
        System.out.println("exp, whole numbers" + hash(java.util.stream.IntStream.rangeClosed(-745, 709).mapToDouble(k -> FastMath.exp(k + 0.37))));
        System.out.println("exp, fractions" + hash(java.util.stream.IntStream.range(0, 1024).mapToDouble(k -> FastMath.exp(3.0 + k / 1024.0))));
        System.out.println("log" + hash(java.util.stream.IntStream.range(0, 1024).mapToDouble(k -> FastMath.log(3.0 + 3.0 * k / 1024.0))));
        java.util.function.LongToDoubleFunction some = k -> Math.scalb((double) ((k * 6364136223846793005L + 1442695040888963407L) >> 11), (int) (k % 7) - 52);
        for (int terms : new int[] { 3, 4 }) {
            System.out.println("sums of " + terms + hash(java.util.stream.IntStream.range(0, 1000).mapToDouble(k -> {
                double[] x = new double[terms], y = new double[terms];
                for (int i = 0; i < terms; i++) { x[i] = some.applyAsDouble(8L * k + 2 * i + 1); y[i] = some.applyAsDouble(8L * k + 2 * i + 2); }
                x[terms - 1] = -(x[0] * y[0] + x[1] * y[1] + (terms == 4 ? x[2] * y[2] : 0.0)) / y[terms - 1];
                return MathArrays.linearCombination(x, y);
            })) + hash(java.util.stream.IntStream.range(0, 1000).mapToDouble(k -> {
                double[] x = new double[4], y = new double[4];
                for (int i = 0; i < terms; i++) { x[i] = some.applyAsDouble(8L * k + 2 * i + 1); y[i] = some.applyAsDouble(8L * k + 2 * i + 2); }
                x[terms - 1] = -(x[0] * y[0] + x[1] * y[1] + (terms == 4 ? x[2] * y[2] : 0.0)) / y[terms - 1];
                return terms == 3 ? MathArrays.linearCombination(x[0], y[0], x[1], y[1], x[2], y[2]) : MathArrays.linearCombination(x[0], y[0], x[1], y[1], x[2], y[2], x[3], y[3]);
            })));
        }
        Gradient far = Gradient.variable(2, 0, 1.0).hypot(Gradient.variable(2, 1, 0x1.0p-27));
        print("hypotenuse", far.getValue(), far.getGradient()[0], far.getGradient()[1]);
        for (int n : new int[] { -730123, -730122, -730121, -730120 }) System.out.println(n + " " + new org.orekit.time.DateComponents(n));
        print("units of the pole", 0.0, org.orekit.utils.units.Unit.ARC_SECOND.toSI(1.0), org.orekit.files.rinex.navigation.RinexNavigationParser.AS_PER_DAY.toSI(1.0), org.orekit.files.rinex.navigation.RinexNavigationParser.AS_PER_DAY2.toSI(1.0));
        double below = 1.0 - 0x1.0p-53;
        print("pow", FastMath.pow(below, 0x1.0p62), FastMath.pow(below, -0x1.0p62), FastMath.pow(below, 0x1.0p63));
        for (int k = 1; k <= 4; k++) {
            UnivariateDerivative2 root = new UnivariateDerivative2(1.7 * k, 1.0, 0.0).rootN(5);
            print("fifth root " + k, root.getValue(), root.getFirstDerivative(), root.getSecondDerivative());
        }
        for (double r : new double[] { 115.3, 118.7, 120.1, 121.9 }) print("combined frequency " + r, MathArrays.linearCombination(154.7, 154.7, -r, r) * 10230000.0);
        for (String s : new String[] { "1e4294967297", "1e2147483648" }) {
            try { org.orekit.time.TimeOffset t = org.orekit.time.TimeOffset.parse(s); System.out.println(s + " " + t.getSeconds() + " " + t.getAttoSeconds()); } catch (RuntimeException e) { System.out.println(s + " " + e); }
        }
    }

    public static void main(String[] args) {
        tables();
        double mu = 3.986004415e14;
        for (int k = 1; k <= 4; k++) {
            Vector3D p = new Vector3D(7.0e6 + 1.1e5 * k, 1.2e6 * k, -3.0e5 * k), v = new Vector3D(-1100.0 * k, 6.9e3, 1.3e3 * k);
            SpacecraftState s = new SpacecraftState(new CartesianOrbit(new PVCoordinates(p, v), FramesFactory.getGCRF(), AbsoluteDate.J2000_EPOCH, mu)).withMass(500.0 + 7 * k);
            Relativity force = new Relativity(mu);
            print("relativity " + k, force.acceleration(s, new double[] { mu }).toArray());
            FieldPVCoordinates<Gradient> pv = new FieldPVCoordinates<>(new FieldVector3D<>(row(0, p.getX(), p.getY(), p.getZ())), new FieldVector3D<>(row(3, v.getX(), v.getY(), v.getZ())));
            Gradient gm = Gradient.variable(7, 6, mu);
            FieldVector3D<Gradient> a = force.acceleration(new FieldSpacecraftState<>(new FieldCartesianOrbit<>(pv, FramesFactory.getGCRF(), new FieldAbsoluteDate<>(gm.getField(), AbsoluteDate.J2000_EPOCH), gm.newInstance(mu))), new Gradient[] { gm });
            print("relativity by state and mu, x " + k, a.getX().getGradient());
            Vector3D push = new IsotropicRadiationSingleCoefficient(3.3 + 0.1 * k, 1.7).radiationPressureAcceleration(s, new Vector3D(1.1e-6, -2.3e-6, 4.1e-6), new double[] { 1.1, 1.7 });
            print("sphere " + k, push.toArray());
            // for these the order of the factors matters
            UnivariateDerivative2 angle = new UnivariateDerivative2(new double[] { 0.246, 0.438, 0.636, 0.802 }[k - 1], 1.0, 0.0).acos();
            print("acos " + k, angle.getValue(), angle.getFirstDerivative(), angle.getSecondDerivative());
            double b = 1.0 - 0.07 * k;
            HansenThirdBodyLinear hansen = new HansenThirdBodyLinear(8, 2);
            hansen.computeInitValues(b, b * b, b * b * b);
            print("hansen " + k, hansen.getDerivative(3, b), hansen.getDerivative(6, b));
            print("carlson " + k, CarlsonEllipticIntegral.rF(new Binary64(0.3 * k), new Binary64(1.0), new Binary64(1.9 + 0.3 * k)).getReal());
        }
    }
}
