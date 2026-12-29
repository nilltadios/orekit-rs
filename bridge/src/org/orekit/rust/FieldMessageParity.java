package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.*;
import java.util.*;
import java.util.function.Function;
import java.util.stream.Stream;
import org.hipparchus.*;
import org.hipparchus.util.*;
import org.orekit.data.*;
import org.orekit.files.rinex.navigation.*;
import org.orekit.gnss.SatelliteSystem;
import org.orekit.orbits.*;
import org.orekit.propagation.*;
import org.orekit.propagation.analytical.gnss.*;
import org.orekit.propagation.analytical.gnss.data.*;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares navigation messages and almanacs with derivatives ({@code FieldGnssOrbitalElements} and all that extend it) with Orekit bit for bit, for all types of numbers: all messages of Orekit's test files, which get
 * elements, corrections and other numbers with derivatives, lose them again, and tell the corrections of the clock. Each part of the numbers is looked at with a message that has these parts for numbers.
 */
public final class FieldMessageParity {
    private static final MethodHandle COUNT = Native.bind("orekit_rs_field_message_count", FunctionDescriptor.of(JAVA_LONG, JAVA_INT));
    private static final MethodHandle MESSAGES = Native.bind("orekit_rs_field_messages", FunctionDescriptor.ofVoid(JAVA_INT, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int GIVEN = count(0), NUMBERS = count(1), WORDS = count(2), BROADCAST = (int) (RustGnss.BROADCAST / 8), DETAILS = WORDS - BROADCAST;

    private final EnvironmentCheck c = new EnvironmentCheck(77);
    private final SplittableRandom r = c.random;

    private static int count(int what) { try { return (int) (long) COUNT.invokeExact(what); } catch (Throwable t) { throw RustTroposphere.wrap(t); } }

    private static long[] details(GNSSOrbitalElements<?> m) {
        // almanacs have none of these
        return m instanceof AbstractNavigationMessage<?> ? Arrays.copyOfRange(RinexWriterParity.details(m), 2, 2 + DETAILS) : new long[DETAILS];
    }

    private static long[] words(GNSSOrbitalElements<?> m) {
        long[] all = Arrays.copyOf(RustGnss.fields(m), WORDS);
        System.arraycopy(details(m), 0, all, BROADCAST, DETAILS);
        return all;
    }

    /** What the messages of a type have beside that. */
    private static List<Object> more(GNSSOrbitalElements<?> m) {
        return switch (m) {
            case GPSAlmanac a -> List.of(a.getSource(), a.getSVN(), a.getHealth(), a.getURA(), a.getSatConfiguration());
            case GalileoAlmanac a -> List.of(a.getHealthE1(), a.getHealthE5a(), a.getHealthE5b(), a.getIOD());
            case QZSSAlmanac a -> List.of(a.getSource(), a.getHealth());
            case BeidouAlmanac a -> List.of(a.getHealth());
            default -> List.of();
        };
    }

    private record Case(GNSSOrbitalElements<?> message, double[] x, AbsoluteDate date) { }

    private static final class Out { final List<double[]> numbers = new ArrayList<>(); final List<long[]> words = new ArrayList<>(); final List<Boolean> same = new ArrayList<>(); }

    private static <T extends CalculusFieldElement<T>, O extends GNSSOrbitalElements<O>> void orekit(FieldKind<T> kind, GNSSOrbitalElements<O> m, Case a, Out out) {
        Numbers<T> in = new Numbers<>(kind, a.x);
        T[] elements = in.some(6);
        T mu = in.next();
        T[] given = in.some(14), parameters = MathArrays.buildArray(kind.field, NonKeplerianDriversFactory.SIZE);
        System.arraycopy(given, 0, parameters, 1, 14);
        T factor = in.next(), shift = in.next();
        FieldPVCoordinates<T> place = in.place();
        FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, a.date, shift), toe = new FieldAbsoluteDate<>(kind.field, m.getDate());
        KeplerianOrbit k = m.getOrbit();
        FieldKeplerianOrbit<T> orbit = new FieldKeplerianOrbit<>(elements[0], elements[1], elements[2], elements[3], elements[4], elements[5], PositionAngleType.MEAN, k.getFrame(), toe, mu);
        FieldGnssOrbitalElements<T, O> fixed = m.toField(kind.field), moving = fixed.toField(orbit, parameters, x -> x.multiply(factor));
        // the clock corrections see position and velocity of a state
        FieldSpacecraftState<T> state = new FieldSpacecraftState<>(new FieldAbsolutePVCoordinates<>(k.getFrame(), at, place));
        Results<T> numbers = new Results<>(kind);
        for (FieldGnssOrbitalElements<T, O> f : List.of(moving, fixed)) for (T x : new FieldClockCorrectionsProvider<>(f, f.getCycleDuration()).getAdditionalData(state)) numbers.put(x);
        T[] array = moving.toArray();
        for (int i = 1; i < array.length; i++) numbers.put(array[i]);
        out.numbers.add(numbers.row(NUMBERS));
        O plain = moving.toNonField();
        out.words.add(words(plain));
        // what has no derivatives comes back as it was
        out.same.add(more(plain).equals(more(m)) && plain.getOrbit().getMu() == mu.getReal() && Objects.equals(plain.getType(), m.getType()) && plain.getAngularVelocity() == m.getAngularVelocity() && plain.getWeeksInCycle() == m.getWeeksInCycle()
            && plain.isCivilianMessage() == m.isCivilianMessage() && moving.isCivilianMessage() == m.isCivilianMessage() && moving.getDate().toAbsoluteDate().equals(m.getDate()));
        for (int i = 0; i < kind.size; i++) {
            int part = i;
            Function<T, Binary64> one = x -> { double[] row = new double[kind.size]; kind.write(x, row, 0); return new Binary64(row[part]); };
            Binary64[] some = MathArrays.buildArray(Binary64Field.getInstance(), array.length);
            for (int j = 1; j < array.length; j++) some[j] = one.apply(array[j]);
            out.words.add(words(moving.toField(new FieldKeplerianOrbit<>(Binary64Field.getInstance(), k), some, one).toNonField()));
        }
    }

    private <T extends CalculusFieldElement<T>> Case given(FieldKind<T> kind, GNSSOrbitalElements<?> m) {
        double[] x = new double[GIVEN * kind.size];
        KeplerianOrbit k = m.getOrbit();
        double[] values = {k.getA() * c.uniform(0.9, 1.1), 0.5 * r.nextDouble(), c.uniform(0, 3), c.uniform(-3, 3), c.uniform(-3, 3), c.uniform(-3, 3), k.getMu() * (r.nextBoolean() ? 1 : 1.01),
            m.getADot(), m.getDeltaN0(), m.getDeltaN0Dot(), m.getIDot(), m.getOmegaDot(), m.getCuc(), m.getCus(), m.getCrc(), m.getCrs(), m.getCic(), m.getCis(), m.getAf0(), m.getAf1(), m.getAf2(),
            r.nextInt(3) == 0 ? 1 : c.uniform(0.5, 2), r.nextBoolean() ? 0 : c.uniform(-1, 1), c.uniform(-2e7, 2e7), c.uniform(-2e7, 2e7), c.uniform(-2e7, 2e7), c.uniform(-4e3, 4e3), c.uniform(-4e3, 4e3), c.uniform(-4e3, 4e3), 0.1, 0.2, -0.3};
        for (int i = 0; i < GIVEN; i++) {
            x[i * kind.size] = i > 6 && i < 21 && r.nextBoolean() ? values[i] * c.uniform(0.5, 1.5) : values[i];
            for (int j = 1; j < kind.size; j++) x[i * kind.size + j] = r.nextInt(6) == 0 ? 0 : (values[i] == 0 ? 1e-9 : values[i]) * c.uniform(-1, 1);
        }
        // up to several cycles of the week number away
        double after = r.nextInt(4) == 0 ? c.uniform(-3e9, 3e9) : c.uniform(-2e5, 2e5);
        return new Case(m, x, m.getDate().shiftedBy(after));
    }

    private void compare(FieldKind<?> kind, List<GNSSOrbitalElements<?>> messages) {
        List<Case> cases = new ArrayList<>();
        for (var m : messages) cases.add(given(kind, m));
        int n = cases.size(), parts = 1 + kind.size;
        Out want = new Out();
        for (Case a : cases) orekit(kind, a.message, a, want);
        try (Arena arena = Arena.ofConfined()) {
            MemorySegment broadcasts = arena.allocate(JAVA_LONG, (long) n * BROADCAST), details = arena.allocate(JAVA_LONG, (long) n * DETAILS), x = arena.allocate(JAVA_DOUBLE, (long) n * GIVEN * kind.size);
            MemorySegment numbers = arena.allocate(JAVA_DOUBLE, (long) n * NUMBERS * kind.size), words = arena.allocate(JAVA_LONG, (long) n * parts * WORDS);
            for (int i = 0; i < n; i++) {
                MemorySegment.copy(RustGnss.fields(cases.get(i).message), 0, broadcasts, JAVA_LONG, 8L * i * BROADCAST, BROADCAST);
                MemorySegment.copy(details(cases.get(i).message), 0, details, JAVA_LONG, 8L * i * DETAILS, DETAILS);
                MemorySegment.copy(cases.get(i).x, 0, x, JAVA_DOUBLE, 8L * i * GIVEN * kind.size, GIVEN * kind.size);
            }
            try { MESSAGES.invokeExact(kind.code, (long) n, broadcasts, details, x, RustTles.epochs(arena, cases.stream().map(Case::date).toList()), numbers, words); } catch (Throwable t) { throw RustTroposphere.wrap(t); }
            double[][] got = RustFrameTree.rows(numbers, n, NUMBERS * kind.size);
            c.compare("clocks and parameters with " + kind.name, n, c.rows(n, i -> got[i]), want.numbers::get);
            long bad = 0;
            for (int i = 0; i < want.words.size(); i++) for (int j = 0; j < WORDS; j++) {
                long a = want.words.get(i)[j], b = words.getAtIndex(JAVA_LONG, (long) i * WORDS + j);
                // the last of eleven whole numbers, after which there is nothing
                if (j == BROADCAST + 5) b &= 0xFFFFFFFFL;
                boolean none = a != b && j >= 2 && Double.isNaN(Double.longBitsToDouble(a)) && Double.isNaN(Double.longBitsToDouble(b));
                if (a != b && !none && bad++ < 3) System.out.println("  " + cases.get(i / parts).message.getClass().getSimpleName() + ", part " + (i % parts - 1) + ", word " + j + ": Orekit " + a + ", Rust " + b);
            }
            c.expect(String.format("%,d messages without derivatives and of one part of %s, %,d words, %,d differ", want.words.size(), kind.name, (long) want.words.size() * WORDS, bad), bad == 0 && !want.same.contains(false));
        }
    }

    /** All messages of Orekit's test files, at most some of each type and file, and almanacs. */
    private static List<GNSSOrbitalElements<?>> messages() throws Exception {
        List<GNSSOrbitalElements<?>> all = new ArrayList<>();
        Path folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources/gnss/navigation");
        List<Path> files;
        try (var list = Files.list(folder)) { files = list.filter(Files::isRegularFile).sorted().toList(); }
        for (Path file : files) {
            RinexNavigation f;
            try { f = new RinexNavigationParser().parse(new DataSource(file.toFile())); } catch (RuntimeException e) { continue; }
            Stream.of(f.getGPSLegacyNavigationMessages(), f.getGPSCivilianNavigationMessages(), f.getGalileoNavigationMessages(), f.getBeidouLegacyNavigationMessages(), f.getBeidouCivilianNavigationMessages(), f.getQZSSLegacyNavigationMessages(),
                f.getQZSSCivilianNavigationMessages(), f.getNavICLegacyNavigationMessages(), f.getNavICL1NVNavigationMessages()).forEach(map -> map.values().stream().flatMap(List::stream).limit(12).forEach(all::add));
        }
        TimeScales t = DataContext.getDefault().getTimeScales();
        for (int k = 0; k < 5; k++) {
            GNSSDate toe = new GNSSDate(new AbsoluteDate(2024, 3, 1 + k, t.getUTC()), RustGnss.SYSTEMS.get(k), t), toc = new GNSSDate(new AbsoluteDate(2024, 3, 1 + k, 5, 0, 0, t.getUTC()), RustGnss.SYSTEMS.get(k), t);
            KeplerianOrbit o = new KeplerianOrbit(2.6e7, 0.01, 1, 0.1, 0.2, 0.3, PositionAngleType.MEAN, org.orekit.frames.FramesFactory.getGCRF(), toe.getDate(), 3.986005e14);
            all.add(switch (k) {
                case 0 -> new GPSAlmanac(t, 1, toe, o, 0, 0, 0, 0, 1e-9, 0, 0, 0, 0, 0, 0, 1e-5, 2e-12, 0, 0, toc, "SEM", 45, 1, 2, 11);
                case 1 -> new GalileoAlmanac(t, 2, toe, o, 0, 0, 0, 0, 1e-9, 0, 0, 0, 0, 0, 0, 1e-5, 2e-12, 0, 0, toc, 1, 2, 3, 4);
                case 2 -> new BeidouAlmanac(t, 3, toe, o, 0, 0, 0, 0, 1e-9, 0, 0, 0, 0, 0, 0, 1e-5, 2e-12, 0, 0, toc, 7);
                case 3 -> new QZSSAlmanac(t, 4, toe, o, 0, 0, 0, 0, 1e-9, 0, 0, 0, 0, 0, 0, 1e-5, 2e-12, 0, 0, toc, "YUMA", 5);
                default -> new NavICAlmanac(t, 5, toe, o, 0, 0, 0, 0, 1e-9, 0, 0, 0, 0, 0, 0, 1e-5, 2e-12, 0, 0, toc);
            });
        }
        return all;
    }

    public static void main(String[] args) throws Throwable {
        Setup.orekitData();
        FieldMessageParity p = new FieldMessageParity();
        List<GNSSOrbitalElements<?>> all = messages();
        Map<String, Integer> types = new TreeMap<>();
        all.forEach(m -> types.merge(m.getClass().getSimpleName(), 1, Integer::sum));
        System.out.println(all.size() + " messages: " + types);
        for (FieldKind<?> kind : FieldKind.all()) p.compare(kind, all);
        p.c.finish();
    }
}
