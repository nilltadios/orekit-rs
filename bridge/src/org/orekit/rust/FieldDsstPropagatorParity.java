package org.orekit.rust;

/**
 * Compares the propagator of mean elements with derivatives with Orekit bit for bit: mean and osculating elements at the start and at the end, zonal and other harmonics, the square of J2, the Sun and
 * the Moon, two integrators, and all that the comparison of the other propagators does.
 */
public final class FieldDsstPropagatorParity {
    private FieldDsstPropagatorParity() { }
    public static void main(String[] args) throws Throwable { FieldPropagatorParity.run(args.length > 0 ? Integer.parseInt(args[0]) : 20, new FieldPropagatorParity(118, 10)); }
}
