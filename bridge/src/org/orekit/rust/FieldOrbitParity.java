package org.orekit.rust;

import java.util.List;

/**
 * Compares coordinates and orbits with derivatives, and their interpolation, with Orekit bit for bit: the value and every derivative, for all types of numbers.
 * Then the speed.
 */
public final class FieldOrbitParity {
    /** Random numbers and dates come from here. */
    final FieldTimeParity p = new FieldTimeParity();
    final EnvironmentCheck c = p.c;

    /** Which part of a comparison to run, by the start of its name; all if empty. */
    static final String KIND = System.getProperty("kind", "");

    static List<FieldKind<?>> kinds() { return FieldKind.all().stream().filter(k -> k.name.startsWith(KIND)).toList(); }

    public static void main(String[] args) {
        int n = args.length > 0 ? 10 * Integer.parseInt(args[0]) : 2_000;
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("coordinates", "orbits");
        FieldOrbitParity p = new FieldOrbitParity();
        FieldCoordinateCases coordinates = new FieldCoordinateCases(p);
        if (parts.contains("coordinates")) for (FieldKind<?> kind : kinds()) coordinates.compare(kind, n);
        FieldOrbitCases orbits = new FieldOrbitCases(p);
        // an orbit gives twice as many numbers and costs much more
        if (parts.contains("orbits")) for (FieldKind<?> kind : kinds()) orbits.compare(kind, n / 4);
        if (args.length == 0) for (FieldKind<?> kind : kinds()) { coordinates.speed(kind); orbits.speed(kind); }
        p.c.finish();
    }
}
