package org.orekit.rust;

import java.util.*;
import java.util.stream.DoubleStream;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.frames.*;
import org.orekit.gnss.antenna.SatelliteType;
import org.orekit.gnss.attitude.*;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.rust.RustGnssAttitudes.*;
import org.orekit.time.*;
import org.orekit.utils.*;

/** Compares the attitudes of navigation satellites with Orekit, bit for bit, most of them near noon and midnight with the Sun close to the plane of the orbit. */
public final class GnssAttitudeParity {
    static final Frame GCRF = FramesFactory.getGCRF();
    static final double MU = Constants.EIGEN5C_EARTH_MU;
    static long failures = 0;
    static AbsoluteDate epoch;
    static CelestialBody sun;

    record Both(Law rust, GNSSAttitudeProvider java) { }

    static GNSSAttitudeProvider provider(Law l) { return provider(l, sun, GCRF); }

    static GNSSAttitudeProvider provider(Law l, ExtendedPositionProvider sun, Frame inertial) {
        AbsoluteDate a = AbsoluteDate.PAST_INFINITY, b = AbsoluteDate.FUTURE_INFINITY;
        return switch (l.kind()) {
            case GENERIC -> new GenericGNSS(a, b, sun, inertial);
            case GPS_IIA -> new GPSBlockIIA(l.rate(), l.bias(), a, b, sun, inertial);
            case GPS_IIF -> new GPSBlockIIF(l.rate(), l.bias(), a, b, sun, inertial);
            case GPS_IIR -> new GPSBlockIIR(l.rate(), a, b, sun, inertial);
            case GLONASS -> new Glonass(l.rate(), a, b, sun, inertial);
            case GALILEO -> new Galileo(l.rate(), a, b, sun, inertial);
            case BEIDOU_GEO -> new BeidouGeo(a, b, sun, inertial);
            case BEIDOU_MEO -> new BeidouMeo(a, b, sun, inertial);
        };
    }

    /** An orbit whose plane is {@code beta} away from the Sun, with the satellite {@code phase} after midnight. */
    static CartesianOrbit orbit(SplittableRandom r, AbsoluteDate date, double beta, double phase) {
        double[] sizes = {25510e3, 26560e3, 27906e3, 29600e3, 42164e3};
        double a = sizes[r.nextInt(5)] * (1 + 1e-3 * r.nextDouble()), e = r.nextInt(4) == 0 ? 0 : 0.02 * r.nextDouble() * r.nextDouble();
        Vector3D s = sun.getPosition(date, GCRF).normalize();
        Vector3D other = Vector3D.crossProduct(s, new Vector3D(r.nextDouble() - 0.5, r.nextDouble() - 0.5, r.nextDouble() - 0.5)).normalize();
        Vector3D w = new Vector3D(FastMath.sin(beta), s, FastMath.cos(beta), other);
        Vector3D midnight = new Vector3D(-1, s, Vector3D.dotProduct(s, w), w).normalize(), later = Vector3D.crossProduct(w, midnight);
        Vector3D up = new Vector3D(FastMath.cos(phase), midnight, FastMath.sin(phase), later), along = Vector3D.crossProduct(w, up);
        double f = 6 * r.nextDouble(), p = a * (1 - e * e), h = FastMath.sqrt(MU / p);
        Vector3D position = new Vector3D(p / (1 + e * FastMath.cos(f)), up), velocity = new Vector3D(h * e * FastMath.sin(f), up, h * (1 + e * FastMath.cos(f)), along);
        // some with other forces
        Vector3D acceleration = r.nextInt(3) != 0 ? Vector3D.ZERO : new Vector3D(-MU / (position.getNorm2Sq() * position.getNorm()), position, 1e-6 * r.nextDouble(), other);
        return new CartesianOrbit(new TimeStampedPVCoordinates(date, position, velocity, acceleration), GCRF, MU);
    }

    static double angle(SplittableRandom r, double... limits) {
        double limit = limits[r.nextInt(limits.length)];
        return FastMath.toRadians(limit * (2 * r.nextDouble() - 1));
    }

    static double[] values(GNSSAttitudeProvider p, CartesianOrbit o, AbsoluteDate date) {
        try {
            return AttitudeParity.values(p.getAttitude(o, date, GCRF).getOrientation());
        } catch (RuntimeException e) {
            double[] none = new double[10];
            Arrays.fill(none, Double.NaN);
            return none;
        }
    }

    static void compare(String name, RustEphemeris planets, int passes, int n, java.util.function.Function<SplittableRandom, Both> draw) { compare(name, planets, passes, n, 1, draw); }

    /** The same with a satellite that goes from one to another of several orbits, as after impulses, so that it sees many turns, also some whose dates are not numbers. */
    static void compare(String name, RustEphemeris planets, int passes, int n, int changes, java.util.function.Function<SplittableRandom, Both> draw) {
        SplittableRandom r = Seeds.random(name.hashCode());
        long bad = 0, undefined = 0, turning = 0;
        for (int k = 0; k < passes; k++) {
            Both law = draw.apply(r);
            AbsoluteDate date = epoch.shiftedBy(3e7 * r.nextDouble());
            // within a turn, around it, or over more than an orbit
            double span = new double[] {600, 5400, 5400, 7200, 100000}[r.nextInt(5)];
            var firsts = new CartesianOrbit[changes];
            for (int i = 0; i < changes; i++) firsts[i] = orbit(r, date, angle(r, 0.01, 0.1, 1, 1, 5, 5, 16, 16, 90), (r.nextInt(2) + (i % 2 == 1 ? 0 : 0.1 * (r.nextDouble() - 0.5))) * FastMath.PI);
            List<AbsoluteDate> dates = new ArrayList<>();
            for (int i = 0; i < n; i++) dates.add(date.shiftedBy(span * (i / (double) n - 0.5 + (k % 3 == 0 ? 0 : 0.3 * r.nextDouble() / n))));
            // some exactly at noon or midnight, where a turn has no dates
            for (int i = 0; changes > 1 && i < n; i += 9) dates.set(i, date);
            switch (r.nextInt(4)) {
                case 0 -> Collections.reverse(dates);
                case 1 -> Collections.shuffle(dates, Seeds.order(k));
                default -> { }
            }
            // one orbit for all dates, or that of each date as in a propagation
            boolean own = r.nextInt(2) == 0;
            List<CartesianOrbit> orbits = dates.stream().map(d -> {
                CartesianOrbit first = changes == 1 ? firsts[0] : firsts[r.nextInt(changes)];
                return own ? first.shiftedBy(d.durationFrom(date)) : first;
            }).toList();
            AngularCoordinates[] got = RustGnssAttitudes.attitudes(planets, law.rust, MU, dates, orbits.stream().map(CartesianOrbit::getPVCoordinates).toList());
            GNSSAttitudeProvider usual = new GenericGNSS(AbsoluteDate.PAST_INFINITY, AbsoluteDate.FUTURE_INFINITY, sun, GCRF);
            for (int i = 0; i < n; i++) {
                double[] a = AttitudeParity.values(got[i]), b = values(law.java, orbits.get(i), dates.get(i));
                if (!Arrays.equals(b, values(usual, orbits.get(i), dates.get(i)))) turning++;
                if (Double.isNaN(b[0])) undefined++;
                for (int j = 0; j < 10; j++) if (Double.doubleToLongBits(a[j]) != Double.doubleToLongBits(b[j])) {
                    if (bad++ < 3) System.out.printf("  %s, pass %d, date %d, value %d: Orekit %s, Rust %s%n", name, k, i, j, b[j], a[j]);
                }
            }
        }
        failures += bad;
        System.out.printf("%-4s %s: %,d values, %,d differ; %,d of %,d attitudes are not towards the Sun, none in %,d cases%n", bad == 0 ? "PASS" : "FAIL", name, 10L * passes * n, bad, turning,
            (long) passes * n, undefined);
    }

    /** Satellites that move straight up or stand still have no attitude. */
    static void straight(RustEphemeris planets) {
        long bad = 0, undefined = 0;
        for (Kind kind : Kind.values()) for (double speed : new double[] {0, 1000, -3000}) {
            Law law = new Law(kind, 0.003, 0.01);
            CartesianOrbit o = new CartesianOrbit(new TimeStampedPVCoordinates(epoch, new Vector3D(2e7, 1e7, 5e6), new Vector3D(speed, new Vector3D(4, 2, 1))), GCRF, MU);
            double[] b = values(provider(law), o, epoch), a;
            a = AttitudeParity.values(RustGnssAttitudes.attitudes(planets, law, MU, List.of(epoch), List.of(o.getPVCoordinates()))[0]);
            if (Double.isNaN(b[0])) undefined++;
            if (!Arrays.equals(a, b)) { bad++; System.out.println("  " + kind + ", speed " + speed + ": Orekit " + Arrays.toString(b) + ", Rust " + Arrays.toString(a)); }
        }
        failures += bad;
        System.out.printf("%-4s satellites that stand still or move straight up, %d of them without an attitude: %d differ%n", bad == 0 ? "PASS" : "FAIL", undefined, bad);
    }

    /** An orbit that Orekit cannot follow to a date at which it looks for the end of a turn, although it can to the date of the attitude. */
    static void unfollowed(RustEphemeris planets) {
        Law law = new Law(Kind.GPS_IIF, 0.0035385322261668943, 0.004447600785464442);
        AbsoluteDate date = epoch.shiftedBy(6980174.176784187);
        CartesianOrbit first = new CartesianOrbit(new TimeStampedPVCoordinates(date, new Vector3D(-2.5097073863491338E7, -66102.52351915278, -3523299.3168287305),
            new Vector3D(77.15358103041311, -260.15319952427734, -618.578411716467), new Vector3D(0.6145725040525821, 0.001618706372875494, 0.08627790217488565)), GCRF, MU);
        List<AbsoluteDate> dates = DoubleStream.of(-49869.04808079301, -48841.94021453716, -47911.23204124074, -46775.0, -45998.934936588856, -44790.5479866196, -43820.20371985072, -42890.25793064372,
            -41840.6337387263, -40999.999999700005, -39928.57249865697).mapToObj(date::shiftedBy).toList();
        List<CartesianOrbit> orbits = dates.stream().map(d -> first.shiftedBy(d.durationFrom(date))).toList();
        AngularCoordinates[] got = RustGnssAttitudes.attitudes(planets, law, MU, dates, orbits.stream().map(CartesianOrbit::getPVCoordinates).toList());
        var java = provider(law);
        long bad = 0, undefined = 0;
        for (int i = 0; i < got.length; i++) {
            double[] a = AttitudeParity.values(got[i]), b = values(java, orbits.get(i), dates.get(i));
            if (Double.isNaN(b[0])) undefined++;
            if (!Arrays.equals(a, b)) bad++;
        }
        failures += bad;
        System.out.printf("%-4s an orbit that cannot be followed to every date, %d of %d without an attitude: %d differ%n", bad == 0 ? "PASS" : "FAIL", undefined, got.length, bad);
    }

    static double rate(SplittableRandom r) { return FastMath.toRadians(r.nextInt(5) == 0 ? FastMath.pow(10, 5 * r.nextDouble() - 4) : 0.05 + 0.3 * r.nextDouble()); }

    public static void main(String[] args) throws Throwable {
        int passes = args.length > 0 ? Integer.parseInt(args[0]) : 1000;
        var data = Setup.orekitData();
        epoch = new AbsoluteDate(2024, 1, 10, TimeScalesFactory.getUTC());
        sun = CelestialBodyFactory.getSun();
        try (RustEphemeris planets = new RustEphemeris(Setup.ephemeris(data), Set.of(RustEphemeris.Body.SUN), epoch.shiftedBy(-10 * 86400), epoch.shiftedBy(370 * 86400))) {
            for (Kind kind : Kind.values()) compare(kind + ", any yaw rate and bias", planets, passes, 100, r -> {
                Law law = new Law(kind, rate(r), FastMath.toRadians(r.nextDouble() * 2 - 1));
                return new Both(law, provider(law));
            });
            for (Kind kind : List.of(Kind.GPS_IIA, Kind.GPS_IIF, Kind.GPS_IIR, Kind.GLONASS, Kind.GALILEO)) compare(kind + " with orbits that change", planets, passes, 100, 8, r -> {
                Law law = new Law(kind, rate(r), FastMath.toRadians(r.nextDouble() * 2 - 1));
                return new Both(law, provider(law));
            });
            straight(planets);
            unfollowed(planets);
            SatelliteType[] types = SatelliteType.values();
            int[] next = {0};
            compare(types.length + " types of satellites with their usual rates", planets, 4 * passes, 100, r -> {
                SatelliteType type = types[next[0]++ % types.length];
                int prn = 1 + r.nextInt(32);
                return new Both(Law.of(r.nextBoolean() ? type.getName() : type.getName().replaceAll("[-_ ]", ""), prn),
                    type.buildAttitudeProvider(AbsoluteDate.PAST_INFINITY, AbsoluteDate.FUTURE_INFINITY, sun, GCRF, prn));
            });
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}
