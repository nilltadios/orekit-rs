package org.orekit.rust;

import java.util.*;
import java.util.stream.*;
import org.hipparchus.exception.Localizable;
import org.orekit.data.*;
import org.orekit.errors.*;
import org.orekit.time.*;

/** Compares the texts of all messages of Orekit and Hipparchus in all languages, with random parts, some of them missing, too many or of another type. Argument: how many texts of each message in each language. */
public final class ErrorsParity {
    static SplittableRandom r = Seeds.random(200);
    static final List<String> TEXTS = List.of("", "EME2000", "a 'quoted' name", "{0}", "x{1,number}", "GCRF/IERS 2010", "line\nbreak", "ü≠°", "C:\\data\\eop.txt", "#,##0.###", "null", "It''s");

    static double number() {
        return switch (r.nextInt(8)) {
            case 0 -> Seeds.strange(r, 1.5);
            case 1 -> r.nextInt(-2000, 2000) / 8.0;
            case 2 -> r.nextInt(-20000, 20000) / 16.0;
            // rounded to nothing, or to the next whole number
            case 3 -> r.nextInt(-50, 50) + (r.nextBoolean() ? 1 : -1) * r.nextDouble(0, 0.001);
            case 4 -> Double.longBitsToDouble(r.nextLong());
            case 5 -> r.nextDouble(-1, 1) * Math.pow(10, r.nextInt(-20, 30));
            case 6 -> Math.rint(r.nextDouble(-1, 1) * 1e6) * Math.pow(10, r.nextInt(-9, 4));
            default -> r.nextDouble(-1e4, 1e4);
        };
    }

    static AbsoluteDate date() {
        return switch (r.nextInt(20)) {
            case 0 -> AbsoluteDate.PAST_INFINITY;
            case 1 -> AbsoluteDate.FUTURE_INFINITY;
            case 2 -> new AbsoluteDate(TimeOffset.NaN);
            default -> new AbsoluteDate(new TimeOffset(r.nextLong(-3_000_000_000L, 2_000_000_000L), r.nextInt(3) == 0 ? 0 : r.nextInt(2) == 0 ? r.nextInt(1000) * 1_000_000_000_000_000L : r.nextLong(1_000_000_000_000_000_000L)));
        };
    }

    static Object part() {
        return switch (r.nextInt(6)) {
            case 0 -> TEXTS.get(r.nextInt(TEXTS.size()));
            case 1 -> date();
            case 2 -> r.nextInt(3) == 0 ? (Object) r.nextLong() : (Object) r.nextInt(-3000, 3000);
            case 3 -> r.nextInt(-20, 20);
            default -> number();
        };
    }

    /** As the constructors of Orekit's exceptions make them: they all give the same text, except that some throw where others give the English text. */
    static String orekit(Localizable m, Locale locale, Object... parts) { return new OrekitException(m, parts).getMessage(locale); }

    public static void main(String[] args) throws java.io.IOException {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 25;
        RustContext context = new RustContext(Setup.orekitData());
        List<Localizable> hipparchus = Arrays.stream(GenerateMessages.HIPPARCHUS).flatMap(Arrays::stream).toList();
        long texts = 0, differ = 0;
        for (boolean own : new boolean[] {true, false}) {
            List<Localizable> all = own ? List.of((Localizable[]) OrekitMessages.values()) : hipparchus;
            for (String language : RustErrors.LANGUAGES) {
                Locale locale = Locale.of(language);
                long before = differ;
                for (int i = 0; i < all.size(); i++) for (int k = 0; k < n; k++) {
                    // numbers where there are only numbers in the text, so that not all patterns for numbers refuse their part
                    boolean numbers = r.nextInt(3) > 0;
                    Object[] parts = IntStream.range(0, r.nextInt(4) == 0 ? r.nextInt(8) : 7).mapToObj(j -> numbers ? (Object) number() : part()).toArray();
                    String java = orekit(all.get(i), locale, parts), rust = RustErrors.text(own, i, language, context, parts);
                    texts++;
                    if (!java.equals(rust) && differ++ < 20) System.out.println("FAIL " + language + " " + all.get(i) + " " + Arrays.toString(parts) + "\n  Java " + java + "\n  Rust " + rust);
                }
                System.out.println((differ == before ? "PASS " : "FAIL ") + (own ? "Orekit" : "Hipparchus") + " in " + language + ": " + all.size() + " messages");
            }
        }
        // without leap seconds
        DataContext.setDefault(new ExceptionalDataContext());
        for (int i = 0; i < 200 * n; i++) {
            int m = r.nextInt(OrekitMessages.values().length);
            Object[] parts = IntStream.range(0, 7).mapToObj(j -> r.nextBoolean() ? date() : part()).toArray();
            String java = orekit(OrekitMessages.values()[m], Locale.US, parts), rust = RustErrors.text(true, m, "en", null, parts);
            texts++;
            if (!java.equals(rust) && differ++ < 20) System.out.println("FAIL in TAI " + OrekitMessages.values()[m] + " " + Arrays.toString(parts) + "\n  Java " + java + "\n  Rust " + rust);
        }
        System.out.println(texts + " texts " + (differ == 0 ? "IDENTICAL" : differ + " DIFFER"));
        System.exit(differ == 0 ? 0 : 1);
    }
}
