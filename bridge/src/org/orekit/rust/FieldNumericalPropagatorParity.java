package org.orekit.rust;

/**
 * Compares numerical propagators with derivatives with Orekit bit for bit: two integrators and all kinds of variables, also without an orbit, with forces that switch on and off, change the mass or
 * need the rate of the attitude, other numbers that are integrated along, and all that the comparison of the other propagators does.
 */
public final class FieldNumericalPropagatorParity {
    private FieldNumericalPropagatorParity() { }
    public static void main(String[] args) throws Throwable { FieldPropagatorParity.run(args.length > 0 ? Integer.parseInt(args[0]) : 100, new FieldPropagatorParity(112, true)); }
}
