package org.orekit.rust;

/**
 * Compares the models of Eckstein-Hechler and Brouwer-Lyddane with derivatives with Orekit bit for bit, from osculating and mean elements, with drag and without, on orbits that they allow and
 * others, with all that the comparison of the other propagators does.
 */
public final class FieldZonalPropagatorParity {
    private FieldZonalPropagatorParity() { }
    public static void main(String[] args) throws Throwable { FieldPropagatorParity.run(args.length > 0 ? Integer.parseInt(args[0]) : 100, new FieldPropagatorParity(113, 5)); }
}
