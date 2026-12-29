package org.orekit.rust;

import java.util.List;

/**
 * Compares coordinates and orbits with derivatives, their interpolation, and values that change at dates, with Orekit bit for bit: the value and every derivative, for all types of numbers.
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
        int n = args.length > 0 ? 10 * Integer.parseInt(args[0]) : 1_000;
        List<String> parts = args.length > 1 ? List.of(args[1].split(",")) : List.of("coordinates", "orbits", "interpolation", "frames", "spans");
        FieldOrbitParity p = new FieldOrbitParity();
        FieldCoordinateCases coordinates = new FieldCoordinateCases(p);
        if (parts.contains("coordinates")) for (FieldKind<?> kind : kinds()) coordinates.compare(kind, n);
        FieldOrbitCases orbits = new FieldOrbitCases(p);
        // an orbit gives twice as many numbers and costs much more
        if (parts.contains("orbits")) for (FieldKind<?> kind : kinds()) orbits.compare(kind, n / 4);
        if (parts.contains("orbits") || parts.contains("plain")) orbits.plain(10 * n);
        if (parts.contains("orbits") || parts.contains("differences")) orbits.differences(n);
        if (parts.contains("orbits") || parts.contains("blended")) {
            orbits.blended(null, 10 * n);
            for (FieldKind<?> kind : kinds()) orbits.blended(kind, n);
        }
        FieldSampleCases samples = new FieldSampleCases(p, orbits);
        if (parts.contains("interpolation")) for (FieldKind<?> kind : kinds()) samples.interpolate(kind, n / 2);
        if (parts.contains("frames")) for (FieldKind<?> kind : kinds()) samples.absolute(kind, n);
        if (parts.contains("spans")) for (FieldKind<?> kind : kinds()) samples.spans(kind, n);
        if (parts.contains("spans")) samples.spans(null, 10 * n);
        if (args.length == 0) for (FieldKind<?> kind : kinds()) { coordinates.speed(kind); orbits.speed(kind); samples.speed(kind); }
        p.c.finish();
    }
}
