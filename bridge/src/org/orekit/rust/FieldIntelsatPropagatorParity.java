package org.orekit.rust;

/**
 * Compares the propagator for Intelsat's eleven elements with derivatives with Orekit bit for bit, between many frames of the Earth, with all that the comparison of the other propagators does.
 */
public final class FieldIntelsatPropagatorParity {
    private FieldIntelsatPropagatorParity() { }
    public static void main(String[] args) throws Throwable { FieldPropagatorParity.run(args.length > 0 ? Integer.parseInt(args[0]) : 100, new FieldPropagatorParity(115, 8)); }
}
