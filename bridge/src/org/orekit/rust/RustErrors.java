package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.concurrent.ConcurrentSkipListMap;
import java.util.regex.MatchResult;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;
import org.hipparchus.exception.Localizable;
import org.hipparchus.exception.LocalizedException;
import org.orekit.errors.OrekitMessages;
import org.orekit.time.AbsoluteDate;

import static java.lang.foreign.ValueLayout.*;

/** The errors of Rust: which message of Orekit they are, and their text. */
public final class RustErrors {
    /** The name of a message, such as {@code NOT_A_DIRECTORY}, and its text. {@code REFUSED}, {@code UNCHECKED}, {@code DAMAGED} and {@code TOLD} are not in Orekit. */
    public record Error(String name, String text) { }

    /** In the order of the Rust side. */
    static final List<String> LANGUAGES = List.of("ca", "da", "de", "el", "en", "es", "fr", "gl", "it", "no", "ro");

    private static final MethodHandle LAST = Native.bind("orekit_rs_last_error", FunctionDescriptor.of(JAVA_LONG, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle TEXT = Native.bind("orekit_rs_error_text", FunctionDescriptor.of(JAVA_LONG, JAVA_BOOLEAN, JAVA_LONG, JAVA_INT, ADDRESS, ADDRESS, JAVA_LONG, ADDRESS, JAVA_LONG));
    private static final MethodHandle NOTED = Native.bind("orekit_rs_noted", FunctionDescriptor.of(ADDRESS, ADDRESS));
    private static final long ROOM = 1_000_000;

    private RustErrors() { }

    /** What gives the UTC of dates in errors where a comparison has no context of its own, in this thread. */
    static final ThreadLocal<RustContext> CLOCK = new ThreadLocal<>();

    private static MemorySegment handle(RustContext c) { return c != null ? c.handle : CLOCK.get() != null ? CLOCK.get().handle : MemorySegment.NULL; }

    private static Error error(MemorySegment out, long n) {
        if (n < 0) return null;
        if (n > ROOM) throw new IllegalStateException("a text of " + n + " bytes");
        String[] parts = new String(out.asSlice(0, n).toArray(JAVA_BYTE), StandardCharsets.UTF_8).split("\t", 2);
        return new Error(parts[0], parts[1]);
    }

    /** The error of the last call on this thread that failed and keeps its error, which is forgotten then; {@code null} if there is none. Dates are in UTC with a context, and in TAI without one. */
    public static Error last(RustContext c, String file) { return last(c, file, "en"); }

    public static Error last(RustContext c, String file, String language) {
        try (Arena arena = Arena.ofConfined()) {
            byte[] name = file.getBytes(StandardCharsets.UTF_8);
            MemorySegment out = arena.allocate(ROOM);
            Error error = error(out, (long) LAST.invokeExact(LANGUAGES.indexOf(language), handle(c), arena.allocateFrom(JAVA_BYTE, name), (long) name.length, out, ROOM)), again = AGAIN.get();
            AGAIN.remove();
            return error == null ? again : error;
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private static final ThreadLocal<Error> AGAIN = new ThreadLocal<>();

    /** An exception with the text of the last error, which can still be asked for. */
    static java.io.IOException refusal(RustContext c, String file) {
        Error error = last(c, file);
        AGAIN.set(error);
        return new java.io.IOException(error == null ? "cannot read " + file : error.text);
    }

    /** How often errors of Java were compared with those of Rust: by the name of the message, or what Rust has instead. */
    static final Map<String, Integer> COMPARED = new ConcurrentSkipListMap<>();

    // what no report has said
    static { Runtime.getRuntime().addShutdownHook(new Thread(() -> { if (!COMPARED.isEmpty()) System.out.println(compared()); })); }

    /** The name and the text of an exception that has a message of Orekit or Hipparchus; {@code null} for others. */
    static Error of(Throwable java) {
        if (TRACES) java.printStackTrace(System.out);
        // an exception that a comparison only passes on
        if (java instanceof IllegalStateException && java.getCause() != null && java.getStackTrace()[0].getClassName().startsWith("org.orekit.rust.")) return of(java.getCause());
        // Orekit has an interface of its own with the name of that of Hipparchus
        Object message = switch (java) {
            case LocalizedException e -> e.getSpecifier();
            case org.orekit.errors.LocalizedException e -> e.getSpecifier();
            default -> null;
        };
        // Java checks an entry of a ZIP archive when it has read all of it, and misses the end of compressed data where it gets there, which may be before or after Orekit finds an error in its text
        if (!(message instanceof Enum<?>) && java instanceof org.orekit.errors.OrekitException && String.valueOf(java.getMessage()).matches("invalid entry .*|unexpected EOF|Unexpected end of ZLIB input stream")) return new Error(OURS, java.getMessage());
        // one that Orekit wraps without a message of its own
        if (!(message instanceof Enum<?>) && java.getCause() instanceof org.orekit.errors.LocalizedException) return of(java.getCause());
        // what functions of the comparison say, and the names of their classes
        if (message instanceof org.hipparchus.exception.DummyLocalizable && java.getStackTrace()[0].getClassName().startsWith("org.orekit.rust.")) return new Error(OURS, java.getMessage());
        if (message == OrekitMessages.BACKWARD_PROPAGATION_NOT_SUPPORTED_BY_TRANSITION_MODEL) return new Error(message.toString(), java.getMessage().replace("model Varying ", "model Duration::Asked "));
        // what a comparison that gives Orekit no data has to do without
        if (withoutUtc && message == OrekitMessages.NO_IERS_UTC_TAI_HISTORY_DATA_LOADED) return new Error(OURS, java.getMessage());
        // what the XML parser of Java says is none of Orekit's messages
        if (!(message instanceof Enum<?> m) || java.getCause() instanceof org.xml.sax.SAXException) return null;
        // Orekit wraps some of those of the comparison
        boolean ours = Stream.iterate(java, Objects::nonNull, Throwable::getCause).anyMatch(e -> e.getStackTrace().length > 0 && e.getStackTrace()[0].getClassName().startsWith("org.orekit.rust."));
        return new Error(List.of("INTERNAL_ERROR", "SIMPLE_MESSAGE").contains(m.name()) && ours ? OURS : m.name(), java.getMessage());
    }

    /** Whether the comparison has no leap seconds for Orekit, so that what Orekit says where it needs them is not compared. */
    static volatile boolean withoutUtc;

    /** With -Dtraces each error of Java shows where it comes from. */
    private static final boolean TRACES = Boolean.getBoolean("traces");

    /** The name of an error that the comparison itself throws, in functions that it gives to Orekit or where Orekit goes on without numbers. Rust has to fail too, but for a reason of its own. */
    private static final String OURS = "OURS";

    /**
     * What is different between an exception of Java and the error of the last call on this thread, which failed too; {@code null} if nothing is. For one without a message Rust must say so.
     * Rust may also refuse a file before, because of some damage that Java passes over or of something that the port does not take, if {@code strict}.
     */
    static String difference(Throwable java, RustContext c, boolean strict) { return difference(java, c, FILE.get(), strict); }

    static String difference(Throwable java, RustContext c, String file, boolean strict) { return difference(of(java), java, last(c, file), strict); }

    /** The same for errors that were taken before. {@code want} is null for an exception without a message of Orekit, {@code java}. */
    static String difference(Error want, Object java, Error got, boolean strict) {
        if (got == null) return "Rust fails without an error\n    Orekit " + (want == null ? java : want);
        boolean own = want != null && (want.name.equals(OURS) || dateless(want, got) || fieldless(want, got) || endless(want, got)) || want == null && List.of("UNCHECKED", "REFUSED", "DAMAGED").contains(got.name);
        // without leap seconds the port has dates in TAI
        boolean same = want != null && want.name.equals(got.name) && (alike(want.text, got.text) || got.text.contains(" TAI") && undated(want.text).equals(undated(got.text)));
        if (!same && !own && !(strict && List.of("DAMAGED", "REFUSED").contains(got.name))) {
            String other = "other error" + "\n    Orekit " + (want == null ? java : want) + "\n    Rust   " + got;
            OTHER.merge((want == null ? java.getClass().getSimpleName() : want.name) + " / " + got.name, other, (first, next) -> first);
            return other;
        }
        COMPARED.merge(same ? want.name : "(" + got.name + ")", 1, Integer::sum);
        return null;
    }

    /**
     * Whether Orekit has asked the forces at a date that is no number, as its integrators do for their first step where the forces at the start have no value, and fails there.
     * The port says what had no value at the start.
     */
    private static boolean dateless(Error want, Error got) {
        // a law that moves the orbit to that date finds no anomaly
        if (want.name.equals("UNABLE_TO_COMPUTE_HYPERBOLIC_ECCENTRIC_ANOMALY") && got.name.equals("NAN_APPEARING_DURING_INTEGRATION")) return got.text.endsWith("near time NaN");
        return want.name.equals("NO_DATA_GENERATED") && want.text.contains("NaN") && List.of("NAN_APPEARING_DURING_INTEGRATION", "REFUSED", "ZERO_NORM", "CANNOT_NORMALIZE_A_ZERO_NORM_VECTOR").contains(got.name);
    }

    /** Whether a detector lacks the model of the magnetic field, which neither side has in some comparisons: there Orekit has no leap seconds either, for which it asks first. */
    private static boolean fieldless(Error want, Error got) { return want.name.equals("NO_IERS_UTC_TAI_HISTORY_DATA_LOADED") && got.name.equals("REFUSED") && got.text.contains("magnetic field"); }

    /** Whether the port stops at a navigation satellite on an orbit with an eccentricity of 1, which has no velocity, where Orekit goes on and only fails at the orbit that it makes from that. */
    private static boolean endless(Error want, Error got) { return want.name.equals("ORBIT_ANOMALY_OUT_OF_HYPERBOLIC_RANGE") && got.name.equals("REFUSED") && got.text.contains("no elements of a navigation satellite"); }

    /** The first of the differences of each kind, by the names of the errors. */
    static final Map<String, String> OTHER = new ConcurrentSkipListMap<>();

    /** The name and the text of any exception; {@code UNCHECKED} for one without a message of Orekit. */
    static Error why(Throwable java) {
        Error error = of(java);
        return error == null ? new Error("UNCHECKED", java.toString()) : error;
    }

    /** What is different between two errors that were kept, if there are both. */
    static String difference(Error java, Error rust) { return java == null || rust == null ? null : difference(java.name.equals("UNCHECKED") ? null : java, java.text, rust, false); }

    /** What a comparison has as numbers where both sides fail: 1, and 2 if the error of the last call is another one than that of Java, which is {@code null} if only Rust fails. */
    static double[] failed(Throwable java) {
        String difference = java == null ? null : difference(java, null, false);
        if (difference != null) System.out.println(difference);
        return new double[] {difference == null ? 1 : 2};
    }

    /** An exception at the end of a line with an answer, as {@code ffi::errors::line} in Rust makes it. */
    static String line(Throwable java) {
        Error error = of(java);
        return (error == null ? "!UNCHECKED" : "!" + error.name + "!" + error.text).replace('|', ' ').replace('\n', ' ');
    }

    /** The error of the last call as {@link #noted} gives it; {@code null} if there is none. */
    static String lastLine(RustContext c) {
        Error error = last(c, FILE.get());
        if (error != null && Boolean.getBoolean("traces")) System.out.println("  Rust: " + error);
        return error == null ? null : (List.of("UNCHECKED", "REFUSED", "DAMAGED", "ENDLESS", "TOLD").contains(error.name) ? "!" + error.name : "!" + error.name + "!" + error.text).replace('|', ' ').replace('\n', ' ');
    }

    private static final ThreadLocal<String> FILE = ThreadLocal.withInitial(() -> "x");

    /** The name that a file has in the errors of Java in this thread, for a comparison that is about files; "x" unless a loader wants another. */
    static void file(String name) { FILE.set(name); }

    private static final Pattern CELL = Pattern.compile("(?<=[|\n])![A-Z][A-Z0-9_x]*(![^|\n]*)?"), DATE = Pattern.compile("-?\\d{4,}-\\d\\d-\\d\\dT[\\d:.]+(Z|[-+]\\d\\d:\\d\\d)?");

    /**
     * Answers of Rust in which each error that is the one at its place in the answers of Java, or that Rust may have instead, is written as in Java. Both have errors as {@link #line} gives them. Dates do not
     * count: with data of its own a text has them in the UTC of these.
     */
    static String matched(String java, String rust) {
        List<String> want = CELL.matcher(java).results().map(MatchResult::group).toList();
        int[] next = {0};
        return CELL.matcher(rust.replaceAll("(?m)^error\\|[^|\n]*\\|!", "error|!")).replaceAll(m -> {
            String w = next[0] < want.size() ? want.get(next[0]++) : "", got = m.group();
            boolean same = DATE.matcher(w).replaceAll("").equals(DATE.matcher(got).replaceAll("")) && !w.equals("!UNCHECKED");
            boolean own = w.startsWith("!" + OURS + "!") || w.equals("!UNCHECKED") && List.of("!UNCHECKED", "!REFUSED", "!DAMAGED").contains(got) || !w.isEmpty() && got.equals("!DAMAGED")
                // of two compressions, Rust undoes the outer one first, and Java finds the damage of the inner one on the way
                || w.equals("!UNCHECKED") && got.matches("!UNEXPECTED_END_OF_FILE!.*\\.(gz|Z)\\.Z");
            if (same || own) COMPARED.merge(same ? w.split("!")[1] : "(" + got.split("!")[1] + ")", 1, Integer::sum);
            return Matcher.quoteReplacement(same || own ? w : got);
        });
    }

    /** The errors of the last call on this thread that notes several of them, by their places in its answer, as lines; they are forgotten then. */
    static Map<Integer, String> noted(RustContext c) {
        Map<Integer, String> all = new TreeMap<>();
        try {
            for (String line : new String(RustCcsds.take((MemorySegment) NOTED.invokeExact(handle(c))), StandardCharsets.UTF_8).split("\n")) {
                String[] parts = line.split("\\|", 2);
                if (parts.length == 2) all.put(Integer.parseInt(parts[0]), parts[1]);
            }
        } catch (Throwable t) { throw new IllegalStateException(t); }
        return all;
    }

    private static String name(String line) { return line.split("!")[1]; }

    /** A text without its dates, for a side that does not know UTC. */
    static String undated(String text) { return DATE.matcher(text).replaceAll("").replace(" TAI", ""); }

    /** Java has half of a character outside of its first 65,536 as a character of its own, which is none in Rust. */
    private static String whole(String text) { return text.replaceAll("[\\x{d800}-\\x{dfff}\\x{10000}-\\x{10ffff}]", "?"); }

    /** What a detector or another thing of Java without a name of its own is called is not compared. */
    private static String nameless(String line) { return line.replaceAll("(?:[\\w$]+[./])+[\\w$/]+@[0-9a-f]{1,8}\\b", "an event detector"); }

    private static final Pattern OBJECT = Pattern.compile("(?<=duplicated abscissa )[\\w.$]+@[0-9a-f]+(?= causes)"), ABSCISSA = Pattern.compile("(?<=duplicated abscissa )\\S+(?= causes)");

    /** With derivatives Orekit fails to put the values into the message of a root that is not found, and shows its pattern (NEW-15); for two states at a date it names an object (NEW-16). */
    private static boolean alike(String java, String rust) {
        if (OBJECT.matcher(java).find()) return ABSCISSA.matcher(java).replaceAll("").equals(ABSCISSA.matcher(rust).replaceAll(""));
        String pattern = OrekitMessages.FIND_ROOT.getSourceString().replace('\n', ' '), known = java.replace('\n', ' ');
        // the frame of the Earth that the comparisons make themselves has the numbers of Orekit's, and another name
        return known.endsWith(pattern) ? rust.contains(" failed to find root between ") : whole(nameless(java)).replace("\"exact ITRF\"", "\"CIO/2010-based ITRF simple EOP\"").equals(whole(rust));
    }

    /** What is different between two lines with errors at the same place, both as {@link #line} makes them; {@code null} if nothing is. */
    static String difference(String java, String rust) {
        boolean same = rust != null && alike(java, rust), own = rust != null && name(java).equals(OURS) || rust != null && name(java).equals("UNCHECKED") && List.of("UNCHECKED", "REFUSED", "DAMAGED").contains(name(rust));
        if (!same && !own) return "other error" + "\n    Orekit " + java + "\n    Rust   " + rust;
        COMPARED.merge(same ? name(java) : "(" + name(rust) + ")", 1, Integer::sum);
        return null;
    }

    /** Why Java has no answers at some places of a call for many of them, to compare with what Rust notes for these places. */
    static final class Reasons {
        private final Map<Integer, String> java = new ConcurrentSkipListMap<>();

        /** One reason at the first place. */
        static Reasons of(Throwable why) { Reasons one = new Reasons(); one.add(0, why); return one; }

        void add(int place, Throwable why) { java.put(place, line(why)); }

        void forget(int place) { java.remove(place); }

        /** The answer of Java, or numbers that are none if it throws, whose reason is kept. */
        double[] tried(int place, int n, java.util.function.Supplier<double[]> orekit) {
            try { return orekit.get(); } catch (RuntimeException e) {
                add(place, e);
                double[] out = new double[n];
                Arrays.fill(out, Double.NaN);
                return out;
            }
        }

        /** How many reasons differ from those that the last call of this thread noted; where only one side fails the answers differ already. */
        int compare(String what, RustContext c) { return compare(what, noted(c)::get); }

        /** The same if Rust gives one reason for all. */
        int compare(String what, String why) { return compare(what, place -> why); }

        private int compare(String what, java.util.function.IntFunction<String> rust) {
            int bad = 0;
            for (var at : java.entrySet()) {
                String difference = difference(at.getValue(), rust.apply(at.getKey()));
                if (difference != null && bad++ < 5) System.out.println(what + " " + at.getKey() + ": " + difference);
            }
            return bad;
        }
    }

    /** What was compared since the last time, for a report. */
    static String compared() {
        String all = COMPARED.values().stream().mapToInt(n -> n).sum() + " errors compared " + COMPARED;
        COMPARED.clear();
        return all;
    }

    /** A message of Orekit, or of Hipparchus in the order of {@link GenerateMessages#HIPPARCHUS}, with whole numbers, numbers, dates and texts. */
    static String text(boolean orekit, int index, String language, RustContext c, Object... parts) {
        StringBuilder codes = new StringBuilder();
        for (Object p : parts) {
            codes.append(switch (p) {
                case Integer n -> "w" + n;
                case Long n -> "w" + n;
                case Double x -> "n" + Double.doubleToRawLongBits(x);
                case AbsoluteDate d -> "d" + d.getSeconds() + " " + d.getAttoSeconds();
                default -> "t" + p;
            }).append('\1');
        }
        try (Arena arena = Arena.ofConfined()) {
            byte[] code = codes.toString().getBytes(StandardCharsets.UTF_8);
            MemorySegment out = arena.allocate(ROOM);
            return error(out, (long) TEXT.invokeExact(orekit, (long) index, LANGUAGES.indexOf(language), handle(c), arena.allocateFrom(JAVA_BYTE, code), (long) code.length, out, ROOM)).text();
        } catch (Throwable t) { throw new IllegalStateException(t); }
    }
}
