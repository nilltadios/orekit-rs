package org.orekit.rust;

/**
 * Compares the propagator for navigation satellites with derivatives with Orekit bit for bit: five systems, from elements and from states, with corrections that have derivatives too, new states on the
 * way, and all else that the comparison of the other propagators does.
 */
public final class FieldGnssPropagatorParity {
    private FieldGnssPropagatorParity() { }
    public static void main(String[] args) throws Throwable { FieldPropagatorParity.run(args.length > 0 ? Integer.parseInt(args[0]) : 100, new FieldPropagatorParity(116, 9)); }
}
