package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares what Orekit refuses with what Rust refuses, one case at a time: both must accept it, or fail with the same message and the same text. Where Java fails without a message of Orekit, Rust says so.
 * Arguments: how many cases of each part, and the names of the parts wanted, otherwise all.
 */
public final class RefusalsParity {
    private static final MethodHandle ASK = Native.bind("orekit_rs_refusals", FunctionDescriptor.of(ADDRESS, ADDRESS, ADDRESS, JAVA_LONG));

    /** Something that Orekit may refuse. */
    interface Try { void run() throws Exception; }

    /** Questions of one part with Orekit's answers. */
    static final class Part {
        final SplittableRandom r;
        private final StringBuilder questions = new StringBuilder();
        private final List<String> answers = new ArrayList<>();

        Part(SplittableRandom r) { this.r = r; }

        /** A question, whose numbers Rust gets by their bits, and what Orekit does for it. */
        void ask(String name, Try orekit, Object... question) {
            questions.append(name);
            for (Object o : question) add(o);
            questions.append('\n');
            String answer = "ok";
            try { orekit.run(); } catch (StackOverflowError | Exception e) { answer = RustErrors.line(e); }
            answers.add(answer);
        }

        private void add(Object o) {
            switch (o) {
                case double[] all -> { for (double x : all) add(x); }
                case int[] all -> { for (int n : all) add(n); }
                case Double x -> questions.append('|').append(Long.toHexString(Double.doubleToRawLongBits(x)));
                case org.hipparchus.geometry.euclidean.threed.Vector3D v -> add(v.toArray());
                case org.orekit.time.AbsoluteDate d -> questions.append('|').append(d.getSeconds()).append('|').append(d.getAttoSeconds());
                case Boolean b -> questions.append('|').append(b ? 1 : 0);
                default -> questions.append('|').append(o);
            }
        }

        int below(int n) { return r.nextInt(n); }
        boolean one(int of) { return r.nextInt(of) == 0; }
        double within(double low, double high) { return r.nextDouble(low, high); }
        <T> T some(List<T> all) { return all.get(below(all.size())); }

        /** Whether all answers of Rust are the same. */
        boolean check(RustContext context, String name) {
            String[] asked = questions.toString().split("\n"), got;
            try (Arena arena = Arena.ofConfined()) {
                byte[] text = questions.toString().getBytes(StandardCharsets.UTF_8);
                got = new String(RustCcsds.take((MemorySegment) ASK.invokeExact(context.handle, arena.allocateFrom(JAVA_BYTE, text), (long) text.length)), StandardCharsets.UTF_8).split("\n");
            } catch (Throwable t) { throw new IllegalStateException(t); }
            Map<String, Integer> kinds = new TreeMap<>(), wrong = new TreeMap<>();
            Map<String, String> examples = new TreeMap<>();
            for (int i = 0; i < asked.length; i++) {
                String want = answers.get(i), kind = kind(want);
                if (want.equals(got[i]) || want.equals("!UNCHECKED") && got[i].equals("!REFUSED")) { kinds.merge(kind, 1, Integer::sum); continue; }
                String how = kind + " but " + (kind.equals(kind(got[i])) ? "another text" : kind(got[i]));
                wrong.merge(how, 1, Integer::sum);
                examples.putIfAbsent(how, asked[i] + "\n      Orekit " + want + "\n      Rust   " + got[i]);
            }
            int failed = wrong.values().stream().mapToInt(n -> n).sum();
            System.out.println((failed == 0 ? "PASS " : "FAIL ") + name + ": " + asked.length + " cases, " + failed + " differ; " + kinds);
            wrong.forEach((how, n) -> System.out.println("  " + n + " times " + how + ": " + examples.get(how)));
            return failed == 0;
        }

        private static String kind(String answer) { return answer.startsWith("!") ? answer.split("!")[1] : answer; }
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 40_000, failed = 0;
        Map<String, java.util.function.BiConsumer<Part, Integer>> parts = new LinkedHashMap<>();
        RefusedOrbits.add(parts);
        RefusedEarth.add(parts);
        RefusedEncounters.add(parts);
        RefusedWays.add(parts);
        RefusedCovariances.add(parts);
        RefusedTles.add(parts);
        RefusedEvents.add(parts);
        RefusedMessages.add(parts);
        RefusedTables.add(parts);
        Set<String> wanted = Arrays.stream(args).skip(1).collect(Collectors.toSet());
        try (RustContext context = new RustContext(Setup.orekitData())) {
            long seed = Long.getLong("orekit.seed", 0);
            for (var e : parts.entrySet()) {
                seed++;
                if (!wanted.isEmpty() && !wanted.contains(e.getKey())) continue;
                Part part = new Part(new SplittableRandom(seed));
                e.getValue().accept(part, n);
                if (!part.check(context, e.getKey())) failed++;
            }
        }
        System.out.println(failed == 0 ? "ALL IDENTICAL" : failed + " PARTS DIFFER");
        System.exit(failed == 0 ? 0 : 1);
    }
}
