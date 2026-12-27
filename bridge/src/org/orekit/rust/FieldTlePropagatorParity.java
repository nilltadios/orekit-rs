package org.orekit.rust;

/**
 * Compares SGP4 and SDP4 with derivatives with Orekit bit for bit, on orbits for each part of these models, with new elements from states on the way, with all that the comparison of the other
 * propagators does.
 */
public final class FieldTlePropagatorParity {
    private FieldTlePropagatorParity() { }
    public static void main(String[] args) throws Throwable { FieldPropagatorParity.run(args.length > 0 ? Integer.parseInt(args[0]) : 100, new FieldPropagatorParity(114, 7)); }
}
