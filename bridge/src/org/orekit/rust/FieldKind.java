package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.util.List;
import java.util.function.*;
import org.hipparchus.*;
import org.hipparchus.analysis.differentiation.*;
import org.hipparchus.util.Binary64;
import org.hipparchus.util.Binary64Field;

import static java.lang.foreign.ValueLayout.*;

/**
 * A type of numbers with derivatives that the Rust side knows by a code. A number is a row of doubles: the value and its partial derivatives, and where
 * it also has derivatives by one variable, the same for each of these.
 */
public abstract class FieldKind<T extends CalculusFieldElement<T>> {
    private static final MethodHandle SIZE = Native.bind("orekit_rs_field_size", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_function_count", FunctionDescriptor.of(JAVA_LONG));
    private static final MethodHandle FUNCTIONS = Native.bind("orekit_rs_field_functions", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS));

    public final int code, size;
    public final String name;
    public final Field<T> field;

    private FieldKind(int code, String name, Field<T> field) {
        this.code = code;
        this.name = name;
        this.field = field;
        try { size = (int) (long) SIZE.invokeExact(code); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }

    /** Reads a number that starts at x[at]. */
    public abstract T read(double[] x, int at);

    public abstract void write(T number, double[] out, int at);

    /** A constant to a power. */
    abstract T power(double base, T exponent);

    static FieldKind<Binary64> plain() {
        return new FieldKind<>(0, "plain numbers", Binary64Field.getInstance()) {
            @Override public Binary64 read(double[] x, int at) { return new Binary64(x[at]); }
            @Override public void write(Binary64 number, double[] out, int at) { out[at] = number.getReal(); }
            @Override Binary64 power(double base, Binary64 exponent) { return new Binary64(base).pow(exponent); }
        };
    }

    /** With 0, 1, 6 or 20 parameters. */
    static FieldKind<Gradient> gradient(int code, int parameters) {
        FieldKind<Gradient> kind = new FieldKind<>(code, parameters + " parameters", GradientField.getField(parameters)) {
            @Override public Gradient read(double[] x, int at) {
                double[] d = new double[parameters];
                System.arraycopy(x, at + 1, d, 0, parameters);
                return new Gradient(x[at], d);
            }
            @Override public void write(Gradient number, double[] out, int at) {
                out[at] = number.getValue();
                System.arraycopy(number.getGradient(), 0, out, at + 1, parameters);
            }
            @Override Gradient power(double base, Gradient exponent) { return Gradient.pow(base, exponent); }
        };
        if (kind.size != 1 + parameters) throw new IllegalStateException("the Rust side has another number of parameters");
        return kind;
    }

    static FieldKind<UnivariateDerivative1> first() {
        return new FieldKind<>(5, "first derivative", UnivariateDerivative1Field.getInstance()) {
            @Override public UnivariateDerivative1 read(double[] x, int at) { return new UnivariateDerivative1(x[at], x[at + 1]); }
            @Override public void write(UnivariateDerivative1 number, double[] out, int at) { out[at] = number.getValue(); out[at + 1] = number.getFirstDerivative(); }
            @Override UnivariateDerivative1 power(double base, UnivariateDerivative1 exponent) { return UnivariateDerivative1.pow(base, exponent); }
        };
    }

    static FieldKind<UnivariateDerivative2> second() {
        return new FieldKind<>(6, "second derivative", UnivariateDerivative2Field.getInstance()) {
            @Override public UnivariateDerivative2 read(double[] x, int at) { return new UnivariateDerivative2(x[at], x[at + 1], x[at + 2]); }
            @Override public void write(UnivariateDerivative2 number, double[] out, int at) {
                for (int i = 0; i < 3; i++) out[at + i] = number.getDerivative(i);
            }
            @Override UnivariateDerivative2 power(double base, UnivariateDerivative2 exponent) { return UnivariateDerivative2.pow(base, exponent); }
        };
    }

    static FieldKind<FieldUnivariateDerivative1<Gradient>> firstOfGradients() {
        FieldKind<Gradient> part = gradient(3, 6);
        return new FieldKind<>(7, "first derivative with 6 parameters", FieldUnivariateDerivative1Field.getUnivariateDerivative1Field(part.field)) {
            @Override public FieldUnivariateDerivative1<Gradient> read(double[] x, int at) { return new FieldUnivariateDerivative1<>(part.read(x, at), part.read(x, at + part.size)); }
            @Override public void write(FieldUnivariateDerivative1<Gradient> number, double[] out, int at) {
                for (int i = 0; i < 2; i++) part.write(number.getDerivative(i), out, at + i * part.size);
            }
            @Override FieldUnivariateDerivative1<Gradient> power(double base, FieldUnivariateDerivative1<Gradient> exponent) { return FieldUnivariateDerivative1.pow(base, exponent); }
        };
    }

    static FieldKind<FieldUnivariateDerivative2<Gradient>> secondOfGradients() {
        FieldKind<Gradient> part = gradient(3, 6);
        return new FieldKind<>(8, "second derivative with 6 parameters", FieldUnivariateDerivative2Field.getUnivariateDerivative2Field(part.field)) {
            @Override public FieldUnivariateDerivative2<Gradient> read(double[] x, int at) {
                return new FieldUnivariateDerivative2<>(part.read(x, at), part.read(x, at + part.size), part.read(x, at + 2 * part.size));
            }
            @Override public void write(FieldUnivariateDerivative2<Gradient> number, double[] out, int at) {
                for (int i = 0; i < 3; i++) part.write(number.getDerivative(i), out, at + i * part.size);
            }
            @Override FieldUnivariateDerivative2<Gradient> power(double base, FieldUnivariateDerivative2<Gradient> exponent) { return FieldUnivariateDerivative2.pow(base, exponent); }
        };
    }

    /** All types: without derivatives, with none, one, six and many parameters, and with derivatives by one variable. */
    static List<FieldKind<?>> all() {
        return List.of(plain(), gradient(1, 0), gradient(2, 1), gradient(3, 6), gradient(4, 20), first(), second(), firstOfGradients(), secondOfGradients());
    }

    /** One row of doubles for these numbers. */
    double[] row(List<T> numbers) {
        double[] row = new double[size * numbers.size()];
        for (int i = 0; i < numbers.size(); i++) write(numbers.get(i), row, i * size);
        return row;
    }

    static int functions() { try { return (int) (long) COUNT.invokeExact(); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    /** What the functions of numbers give for n items, each with eight numbers and four plain ones. */
    void functions(long n, MemorySegment x, MemorySegment p, MemorySegment out) {
        RustTroposphere.check(n, x, 8L * size); RustTroposphere.check(n, p, 4); RustTroposphere.check(n, out, (long) functions() * size);
        try { FUNCTIONS.invokeExact(code, n, x, p, out); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
    }
}
