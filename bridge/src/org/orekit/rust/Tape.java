package org.orekit.rust;

import java.io.*;
import java.lang.foreign.*;
import java.lang.invoke.*;
import java.nio.*;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.concurrent.ConcurrentSkipListMap;
import java.util.zip.GZIPOutputStream;

import static java.lang.foreign.ValueLayout.*;

/**
 * Records what a comparison asks the Rust library and what it gets, so that a test without Java can ask the same again (tests/replay, docs/PURE-RUST.md).
 * Only a comparison that finds all bits equal to Orekit's leaves a tape. tools/record.sh runs it; without -Dorekit.tape nothing here does anything.
 *
 * With -Dorekit.spoil=function/place one kind of result gets a wrong last bit before the comparison sees it: a comparison that still finds
 * nothing wrong does not check that result.
 */
final class Tape {
    private static final String FILE = System.getProperty("orekit.tape"), SPOIL = System.getProperty("orekit.spoil");
    static final boolean ON = FILE != null || SPOIL != null;
    /** Longer pieces are files of their own, which the tapes share. */
    private static final int LONG = 32768;
    private static final ConcurrentSkipListMap<Long, Region> REGIONS = new ConcurrentSkipListMap<>();
    private static final Map<Long, Integer> HANDLES = new HashMap<>();
    private static final Map<String, Integer> NAMES = new LinkedHashMap<>();
    private static final ByteArrayOutputStream OUT = new ByteArrayOutputStream(1 << 20);
    /** What has given an address: the function, and its first number of 32 bits, which often says which of several tables. */
    private static final Map<Long, String> GIVERS = new HashMap<>();
    private static final Map<String, long[]> KINDS = new TreeMap<>();
    /** Functions of Java that Rust may call, and what they have answered during this call. */
    private static final Map<Long, Integer> STUBS = new HashMap<>();
    private static final List<Answer> ANSWERS = Collections.synchronizedList(new ArrayList<>());
    private record Answer(int stub, byte[] question, byte[] answer, int result) { }
    private static int regions = 0, handles = 0;
    /** How many bytes the calls of a function with the same numbers of 32 bits may take on the tape before only every second of them is kept, and each quarter more before it is every fourth, eighth...
     * Calls with which something of Rust begins, changes or ends are always kept. */
    private static final long QUOTA = Long.getLong("orekit.tape.quota", Long.MAX_VALUE);
    private static final Map<String, long[]> TAKEN = new HashMap<>();
    /** Places that a comparison does not check, as in tests/tapes/unchecked.txt. */
    private static final Set<String> UNCHECKED = new HashSet<>();
    /** Function, slash and argument for all arguments that Rust may write to, see tools/gen_replay_table.py. */
    private static final Set<String> MUTABLE = new HashSet<>();
    /** Fingerprints of the calls that the tape needs, see tools/choose_calls.py; -Dorekit.tape.names=true writes them on the tape. */
    private static final Set<Long> CHOSEN = new HashSet<>();
    private static final boolean FINGERPRINTS = Boolean.getBoolean("orekit.tape.names");
    private static long left = 0;
    private static final Map<String, long[]> BY_FUNCTION = new HashMap<>();
    private static final Set<String> PIECES = new HashSet<>();
    private static boolean broken = false;

    /** Memory that Java has given: `known` is what the tape says about it. */
    private static final class Region {
        final long base, size;
        MemorySegment all;
        int id = -1;
        byte[] known;
        Region(long base, long size) { this.base = base; this.size = size; }
        byte[] now() { return all.toArray(JAVA_BYTE); }
    }

    private record Function(String name, MethodHandle handle, FunctionDescriptor type) { }

    private Tape() { }

    static {
        if (System.getProperty("orekit.tape.chosen") != null) try { for (String l : Files.readAllLines(Path.of(System.getProperty("orekit.tape.chosen")))) CHOSEN.add(Long.parseUnsignedLong(l.trim(), 16)); } catch (IOException e) { throw new UncheckedIOException(e); }
        if (FILE != null) try { MUTABLE.addAll(Files.readAllLines(Path.of("target/tape/mutable.txt"))); } catch (IOException e) { throw new UncheckedIOException(e); }
        // all lines, whichever comparison they are for: more is written in full then
        if (FILE != null) try (var lines = Files.lines(Path.of("tests/tapes/unchecked.txt"))) { lines.forEach(l -> { if (l.contains(" ")) UNCHECKED.add(l.split(" ")[1].replaceAll("@.*", "")); }); } catch (IOException e) { throw new UncheckedIOException(e); }
        if (FILE != null) Runtime.getRuntime().addShutdownHook(new Thread(Tape::finish));
        // with -Dorekit.spoil=list only the kinds are counted
        if ("list".equals(SPOIL)) Runtime.getRuntime().addShutdownHook(new Thread(() -> KINDS.forEach((k, n) -> System.out.println("KIND " + k + " " + n[0]))));
    }

    // ------------------------------------------------------------------ memory

    /** An arena whose pieces the tape knows. */
    private record Known(Arena inner, List<Long> mine) implements Arena {
        @Override public MemorySegment allocate(long size, long align) {
            MemorySegment s = inner.allocate(size, align);
            if (size > 0) {
                Region r = new Region(s.address(), size);
                r.all = MemorySegment.ofAddress(s.address()).reinterpret(size);
                REGIONS.put(s.address(), r);
                synchronized (mine) { mine.add(s.address()); }
            }
            return s;
        }
        @Override public MemorySegment.Scope scope() { return inner.scope(); }
        @Override public void close() {
            synchronized (Tape.class) {
                for (long at : mine) { Region r = REGIONS.remove(at); if (r != null && r.id >= 0) { OUT.write(3); number(r.id); } }
                inner.close();
            }
        }
    }
    static Arena confined() { return ON ? new Known(Arena.ofConfined(), new ArrayList<>()) : Arena.ofConfined(); }
    static Arena shared() { return ON ? new Known(Arena.ofShared(), new ArrayList<>()) : Arena.ofShared(); }
    /** Never freed, so that no address comes twice. */
    static Arena auto() { return ON ? new Known(Arena.global(), new ArrayList<>()) : Arena.ofAuto(); }

    /** A function that Rust may call. Its arguments are at most one whole number, then addresses of memory with these sizes; the last one gets the answer. */
    static MemorySegment stub(MethodHandle target, FunctionDescriptor type, Arena arena, long... sizes) {
        if (FILE == null) return Linker.nativeLinker().upcallStub(target, type, arena);
        synchronized (Tape.class) {
            int id = STUBS.size();
            try {
                MethodHandle asked = MethodHandles.lookup().findStatic(Tape.class, "asked", MethodType.methodType(Object.class, int.class, MethodHandle.class, long[].class, Object[].class));
                MethodHandle all = MethodHandles.insertArguments(asked, 0, id, target, sizes).asCollector(Object[].class, target.type().parameterCount()).asType(target.type());
                // never freed, so that no address comes twice
                MemorySegment s = Linker.nativeLinker().upcallStub(all, type, Arena.global());
                STUBS.put(s.address(), id);
                OUT.write(7); number(target.type().parameterCount() - sizes.length); number(sizes.length); for (long n : sizes) number(n);
                return s;
            } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
        }
    }

    private static Object asked(int id, MethodHandle target, long[] sizes, Object[] arguments) throws Throwable {
        ByteArrayOutputStream question = new ByteArrayOutputStream();
        int first = arguments.length - sizes.length;
        for (int i = 0; i < first; i++) question.writeBytes(ByteBuffer.allocate(8).order(ByteOrder.LITTLE_ENDIAN).putLong(((Number) arguments[i]).longValue()).array());
        for (int i = 0; i + 1 < sizes.length; i++) if (sizes[i] > 0) question.writeBytes(((MemorySegment) arguments[first + i]).reinterpret(sizes[i]).toArray(JAVA_BYTE));
        Object result = target.invokeWithArguments(arguments);
        byte[] answer = ((MemorySegment) arguments[arguments.length - 1]).reinterpret(sizes[sizes.length - 1]).toArray(JAVA_BYTE);
        ANSWERS.add(new Answer(id, question.toByteArray(), answer, result instanceof Integer n ? n : 0));
        return result;
    }

    private static Region region(long address) {
        var e = REGIONS.floorEntry(address);
        return e != null && address < e.getKey() + e.getValue().size ? e.getValue() : null;
    }

    /** Whether this can be an address that Rust gave. */
    private static boolean address(long w) { return w >= 0x5500_0000_0000L && w < 0x8000_0000_0000L && (w % 8 == 0 || STUBS.containsKey(w)); }

    private static long word(byte[] b, int at) { return (long) LONGS.get(b, at); }
    private static final VarHandle LONGS = MethodHandles.byteArrayViewVarHandle(long[].class, ByteOrder.LITTLE_ENDIAN);

    // ------------------------------------------------------------------ writing

    private static void number(long n) { while ((n & ~127L) != 0) { OUT.write((int) (n & 127 | 128)); n >>>= 7; } OUT.write((int) n); }
    private static void signed(long n) { number(n << 1 ^ n >> 63); }
    private static void raw(long bits) { for (int i = 0; i < 8; i++) OUT.write((int) (bits >>> 8 * i)); }
    private static void text(String s) { byte[] b = s.getBytes(java.nio.charset.StandardCharsets.UTF_8); number(b.length); OUT.writeBytes(b); }

    /** An address: 2 null, 3 in memory of Java, 4 one that Rust gave earlier, 9 a function, 5 none of these. */
    private static void reference(long address) {
        Region r;
        Integer h;
        if (address == 0) OUT.write(2);
        else if ((h = STUBS.get(address)) != null) { OUT.write(9); number(h); }
        else if ((r = region(address)) != null) { OUT.write(3); number(r.id); number(address - r.base); }
        else if ((h = HANDLES.get(address)) != null) { OUT.write(4); number(h); }
        else { OUT.write(5); number(address); System.err.println("TAPE: an address from nowhere " + Long.toHexString(address)); broken = true; }
    }

    /** Bytes whose number is known: 0 and the bytes, 1 and the name of a file, 2 and where on the tape the same bytes have been. */
    private static void content(byte[] b) {
        if (b.length >= LONG) { OUT.write(1); text(keep(b)); return; }
        if (b.length >= 256) {
            Integer before = WRITTEN.get(name(b));
            if (before != null) { OUT.write(2); number(before); return; }
        }
        OUT.write(0);
        if (b.length >= 256) WRITTEN.put(name(b), OUT.size());
        OUT.writeBytes(b);
    }
    /** Long pieces that this run has written without another one. */
    private static final Map<String, byte[]> WHOLE = new LinkedHashMap<>();
    private static final Map<String, Integer> WRITTEN = new HashMap<>();

    private static String name(byte[] b) {
        try { return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(b)).substring(0, 16); } catch (java.security.GeneralSecurityException e) { throw new IllegalStateException(e); }
    }

    /** The checksum of memory after a call, without the addresses in it, and these. */
    private static void checksum(byte[] from, byte[] to) {
        byte[] all = to.clone();
        List<Integer> addresses = new ArrayList<>();
        for (int at = 0; at + 8 <= all.length; at += 8) {
            long w = word(to, at);
            if (address(w)) { LONGS.set(all, at, 0L); if (w != word(from, at)) addresses.add(at); }
            else if (Double.isNaN(Double.longBitsToDouble(w))) LONGS.set(all, at, 0x7FF8000000000000L);
        }
        long h = 0xCBF29CE484222325L;
        for (int at = 0; at + 8 <= all.length; at += 8) h = Long.rotateLeft((h ^ word(all, at)) * 0x9E3779B97F4A7C15L, 29);
        for (int at = all.length & ~7; at < all.length; at++) h = Long.rotateLeft((h ^ all[at] & 0xFF) * 0x9E3779B97F4A7C15L, 29);
        raw(h);
        number(addresses.size());
        for (int at : addresses) {
            number(at / 8);
            long w = word(to, at);
            if (region(w) == null) { OUT.write(6); number(given(w)); } else reference(w);
        }
    }

    private static String place(Region r, Object[] arguments) {
        int place = -1;
        for (int k = 0; k < arguments.length; k++) if (arguments[k] instanceof MemorySegment s && region(s.address()) == r) place = k;
        return place < 0 ? "deep" : String.valueOf(place);
    }

    private static int given(long address) { LOST.remove(address); HANDLES.put(address, handles); return handles++; }

    /** What differs between two states of a region: pieces, each with its place and content, then the addresses among them.
     * Addresses that Rust has written get a number. */
    private static void change(byte[] from, byte[] to, boolean byRust) {
        List<int[]> pieces = new ArrayList<>();
        int n = to.length;
        for (int i = 0; i < n; ) {
            if (from[i] == to[i]) {
                int m = Arrays.mismatch(from, i, n, to, i, n);
                if (m < 0) break;
                i += m;
            }
            int start = i & ~7, end = i, same = 0;
            // pieces with at least 16 equal bytes between them
            while (i < n && same < 16) { if (from[i] == to[i]) same++; else { same = 0; end = i + 1; } i++; }
            pieces.add(new int[] {start, Math.min(n, end + 7 & ~7)});
        }
        number(pieces.size());
        List<Integer> addresses = new ArrayList<>();
        int last = 0;
        for (int[] p : pieces) {
            number((p[0] - last) / 8);
            number(p[1] - p[0]);
            last = p[0];
            byte[] piece = Arrays.copyOfRange(to, p[0], p[1]);
            for (int at = 0; at + 8 <= piece.length; at += 8) {
                long w = word(piece, at);
                if (!address(w)) continue;
                if (region(w) == null && !byRust && !HANDLES.containsKey(w) && !STUBS.containsKey(w)) { System.err.println("TAPE: looks like an address " + Long.toHexString(w)); continue; }
                addresses.add(p[0] + at);
                LONGS.set(piece, at, 0L);
            }
            content(piece);
        }
        number(addresses.size());
        for (int at : addresses) {
            number(at / 8);
            long w = word(to, at);
            if (byRust && region(w) == null) { OUT.write(6); number(given(w)); } else reference(w);
        }
    }

    /** Everything that can be reached from the arguments. */
    private static List<Region> reached(Object[] arguments) {
        Set<Region> all = new LinkedHashSet<>();
        Deque<Region> open = new ArrayDeque<>();
        for (Object a : arguments) if (a instanceof MemorySegment s && s.address() != 0) {
            Region r = region(s.address());
            if (r != null && all.add(r)) open.add(r);
        }
        while (!open.isEmpty()) {
            Region r = open.poll();
            MemorySegment s = r.all;
            for (long at = 0; at + 8 <= r.size; at += 8) {
                long w = s.get(JAVA_LONG_UNALIGNED, at);
                if (address(w & ~7)) { Region t = region(w); if (t != null && all.add(t)) open.add(t); }
            }
        }
        return new ArrayList<>(all);
    }

    // ------------------------------------------------------------------ files

    /** The only folder whose files go to the tape. A test puts its own number in the place of the zeros. */
    static final Path FOLDER = Path.of("/tmp/orekit-rs-tape/00000000");
    private static final Map<String, byte[]> FILES = new TreeMap<>();

    /** What is in a folder. Other threads may change it meanwhile; what is gone when it is read does not matter to this call. */
    private static void look(Path folder, Map<String, byte[]> now) {
        File[] all = folder.toFile().listFiles();
        if (all == null) return;
        for (File f : all) {
            String name = FOLDER.relativize(f.toPath()).toString();
            if (f.isDirectory()) { now.put(name, null); look(f.toPath(), now); }
            else try { now.put(name, Files.readAllBytes(f.toPath())); } catch (IOException e) { }
        }
    }

    /** Writes down which files and folders are there that were not, or have other contents, and which are gone. */
    private static void files() throws IOException {
        Map<String, byte[]> now = new TreeMap<>();
        look(FOLDER, now);
        List<String> gone = new ArrayList<>(FILES.keySet());
        gone.removeIf(p -> now.containsKey(p) && (now.get(p) == null) == (FILES.get(p) == null));
        // what is in a folder goes before it
        for (String p : gone.reversed()) { OUT.write(11); text(p); FILES.remove(p); }
        now.forEach((p, content) -> {
            if (FILES.containsKey(p) && Arrays.equals(FILES.get(p), content)) return;
            FILES.put(p, content);
            if (content == null) { OUT.write(9); text(p); return; }
            OUT.write(10); text(p); number(content.length);
            content(content);
        });
    }

    // ------------------------------------------------------------------ calls

    static MethodHandle watch(String name, MethodHandle handle, FunctionDescriptor type) {
        if (!ON) return handle;
        try {
            var call = MethodHandles.lookup().findStatic(Tape.class, "call", MethodType.methodType(Object.class, Function.class, Object[].class));
            return call.bindTo(new Function(name, handle, type)).asCollector(Object[].class, handle.type().parameterCount()).asType(handle.type());
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    private static synchronized Object call(Function f, Object[] arguments) throws Throwable {
        List<Region> all = reached(arguments);
        List<byte[]> before = new ArrayList<>();
        String kind = null;
        long fingerprint = FILE != null && (FINGERPRINTS || !CHOSEN.isEmpty()) ? fingerprint(f, arguments, all) : 0;
        int start = OUT.size();
        if (FILE != null && QUOTA < Long.MAX_VALUE) {
            StringBuilder text = new StringBuilder(f.name);
            // what ends something on the tape is needed there, and what uses something that is not on it cannot be
            boolean needed = CHOSEN.contains(fingerprint) || f.name.matches(".*_(free|take|close)"), lost = uses(arguments, all);
            for (int k = 0; k < arguments.length; k++) {
                if (arguments[k] instanceof Integer n) text.append(' ').append(n);
                if (arguments[k] instanceof MemorySegment s && HANDLES.containsKey(s.address()) && MUTABLE.contains(f.name + "/" + k)) needed = true;
            }
            if (!needed || lost) {
                kind = text.toString();
                // bytes, calls, and how many of these are kept: one in so many
                long[] taken = TAKEN.computeIfAbsent(kind, k -> new long[] {0, 0, 1});
                while (taken[2] < 1 << 20 && taken[0] >= QUOTA * (4 + Long.numberOfTrailingZeros(taken[2])) / 4) taken[2] *= 2;
                Set<Long> given = words(all);
                if (lost || taken[1]++ % taken[2] != 0) {
                    left++;
                    Object result = f.handle.invokeWithArguments(arguments);
                    ANSWERS.clear();
                    if (result instanceof MemorySegment s && s.address() != 0 && region(s.address()) == null) lose(s.address());
                    for (Region r : all) if (r.size < 4096) for (long at = 0; at + 8 <= r.size; at += 8) {
                        long w = r.all.get(JAVA_LONG_UNALIGNED, at);
                        if (address(w) && region(w) == null && !STUBS.containsKey(w) && !holds(r, at, w) && (!HANDLES.containsKey(w) || !given.contains(w))) lose(w);
                    }
                    return result;
                }
            }
        }
        if (FILE != null) {
            files();
            for (Region r : all) if (r.id < 0) { r.id = regions++; r.known = new byte[(int) r.size]; OUT.write(1); number(r.size); }
            for (Region r : all) {
                byte[] now = r.now();
                if (!Arrays.equals(now, r.known)) { OUT.write(2); number(r.id); change(r.known, now, false); r.known = now; }
            }
        } else for (Region r : all) before.add(r.now());
        Object result = f.handle.invokeWithArguments(arguments);
        givers(f, arguments, all, result);
        if (SPOIL != null) return spoil(f, arguments, all, before, result);
        if (FINGERPRINTS) { OUT.write(12); raw(fingerprint); }
        List<Answer> answers = List.copyOf(ANSWERS);
        ANSWERS.clear();
        if (!answers.isEmpty()) {
            OUT.write(6);
            number(answers.size());
            for (Answer a : answers) { number(a.stub); number(a.question.length); OUT.writeBytes(a.question); number(a.answer.length); OUT.writeBytes(a.answer); signed(a.result); }
        }
        OUT.write(4);
        Integer id = NAMES.get(f.name);
        if (id == null) { number(NAMES.size()); NAMES.put(f.name, NAMES.size()); text(f.name); } else number(id);
        number(arguments.length);
        for (Object a : arguments) switch (a) {
            case Double d -> { OUT.write(1); raw(Double.doubleToRawLongBits(d)); }
            case MemorySegment s -> { if (s.address() != 0 && s.byteSize() == 0 && region(s.address()) == null && !HANDLES.containsKey(s.address()) && !STUBS.containsKey(s.address())) OUT.write(7); else reference(s.address()); }
            case Boolean b -> { OUT.write(10); signed(b ? 1 : 0); }
            case Integer n -> { OUT.write(0); signed(n); }
            case Number n -> { OUT.write(10); signed(n.longValue()); }
            default -> throw new IllegalStateException(a.getClass().getName());
        }
        switch (result) {
            case null -> OUT.write(8);
            case Double d -> { OUT.write(1); raw(Double.doubleToRawLongBits(d)); }
            case MemorySegment s -> { if (s.address() == 0 || region(s.address()) != null) reference(s.address()); else { OUT.write(6); number(given(s.address())); } }
            case Boolean b -> { OUT.write(0); signed(b ? 1 : 0); }
            case Number n -> { OUT.write(0); signed(n.longValue()); }
            default -> throw new IllegalStateException(result.getClass().getName());
        }
        boolean short_ = kind != null && TAKEN.get(kind)[0] * 4 >= QUOTA;
        List<Region> changed = new ArrayList<>();
        List<byte[]> news = new ArrayList<>();
        for (Region r : all) { byte[] now = r.now(); if (!Arrays.equals(now, r.known)) { changed.add(r); news.add(now); } }
        number(changed.size());
        for (int i = 0; i < changed.size(); i++) {
            Region r = changed.get(i);
            number(r.id);
            // results of which the tape has enough in full are there as a checksum
            if (short_ && r.size >= 64 && !UNCHECKED.contains(f.name + "/" + place(r, arguments))) { OUT.write(1); checksum(r.known, news.get(i)); }
            else { OUT.write(0); change(r.known, news.get(i), true); }
            r.known = news.get(i);
        }
        BY_FUNCTION.merge(f.name, new long[] {1, OUT.size() - start}, (a, b) -> new long[] {a[0] + b[0], a[1] + b[1]});
        if (kind != null) TAKEN.get(kind)[0] += OUT.size() - start;
        if (OUT.size() > 600_000_000) { System.err.println("TAPE: too long"); broken = true; Runtime.getRuntime().halt(3); }
        return result;
    }

    /** Addresses that calls have given which are not on the tape. */
    private static final Set<Long> LOST = new HashSet<>();
    private static void lose(long address) { LOST.add(address); HANDLES.remove(address); }

    /** The addresses of Rust that are in memory now. */
    private static Set<Long> words(List<Region> all) {
        Set<Long> found = new HashSet<>();
        for (Region r : all) for (long at = 0; at + 8 <= r.size && r.size < 65536; at += 8) { long w = r.all.get(JAVA_LONG_UNALIGNED, at); if (address(w) && region(w) == null) found.add(w); }
        return found;
    }

    private static boolean uses(Object[] arguments, List<Region> all) {
        if (LOST.isEmpty()) return false;
        for (Object a : arguments) if (a instanceof MemorySegment s && LOST.contains(s.address()) && region(s.address()) == null) return true;
        return words(all).stream().anyMatch(LOST::contains);
    }

    /** What a call asks, whatever the addresses are and whenever it comes: the function, the numbers, and the memory without addresses. */
    private static long fingerprint(Function f, Object[] arguments, List<Region> all) {
        long h = f.name.hashCode();
        for (Object a : arguments) h = mix(h, switch (a) { case MemorySegment s -> 0; case Double d -> Double.doubleToRawLongBits(d); case Boolean b -> b ? 1 : 0; case Number n -> n.longValue(); default -> 0; });
        for (Region r : all) {
            byte[] b = r.now();
            for (int at = 0; at + 8 <= b.length; at += 8) { long w = word(b, at); h = mix(h, address(w) ? 0 : w); }
            for (int at = b.length & ~7; at < b.length; at++) h = mix(h, b[at]);
        }
        return h;
    }
    private static long mix(long h, long w) { return Long.rotateLeft((h ^ w) * 0x9E3779B97F4A7C15L, 29); }

    /** Whether the tape has this word already. */
    private static boolean holds(Region r, long at, long w) { return r.known != null && word(r.known, (int) at) == w; }

    private static void givers(Function f, Object[] arguments, List<Region> all, Object result) {
        String label = f.name + Arrays.stream(arguments).filter(Integer.class::isInstance).findFirst().map(n -> "(" + n + ")").orElse("");
        if (result instanceof MemorySegment s) GIVERS.put(s.address(), label);
        for (Region r : all) for (long at = 0; at + 8 <= r.size && r.size < 4096; at += 8) {
            long w = r.all.get(JAVA_LONG_UNALIGNED, at);
            if (address(w) && !HANDLES.containsKey(w) && region(w) == null) GIVERS.putIfAbsent(w, label);
        }
    }

    /** Memory of Rust that Java reads: its content belongs to the results. */
    static synchronized MemorySegment view(MemorySegment s, long size) {
        MemorySegment all = s.reinterpret(size);
        if (!ON || size == 0) return all;
        if (SPOIL != null) {
            return note(GIVERS.get(s.address()) + "/view", size) ? Arena.global().allocateFrom(JAVA_BYTE, flipped(all.toArray(JAVA_BYTE), null)) : all;
        }
        if (!HANDLES.containsKey(s.address()) || region(s.address()) != null) return all;
        OUT.write(5);
        reference(s.address());
        number(size);
        change(new byte[(int) size], all.toArray(JAVA_BYTE), true);
        return all;
    }

    // ------------------------------------------------------------------ results that a comparison does not check

    /** Counts this kind of result; true if it is the one to change. With -Dorekit.spoil.only=n only its n-th occurrence is. */
    private static boolean note(String kind, long n) {
        long k = KINDS.computeIfAbsent(kind, x -> new long[1])[0]++;
        return kind.equals(WHAT) && (ONLY < 0 || k == ONLY);
    }
    /** `place@width:bytes` changes only these bytes of each row with this width. */
    private static final String WHAT = SPOIL == null ? null : SPOIL.replaceAll("@.*", "");
    private static final int WIDTH = SPOIL == null || !SPOIL.contains("@") ? 0 : Integer.parseInt(SPOIL.replaceAll(".*@|:.*", ""));
    private static final int[] BYTES = WIDTH == 0 ? null : Arrays.stream(SPOIL.replaceAll(".*:", "").split(",")).mapToInt(Integer::parseInt).toArray();
    private static final long ONLY = Long.getLong("orekit.spoil.only", -1);

    /** The last bit of all words that differ from before, but not of addresses. */
    private static byte[] flipped(byte[] now, byte[] before) {
        byte[] out = now.clone();
        if (WIDTH > 0) { for (int row = 0; row + WIDTH <= now.length; row += WIDTH) for (int b : BYTES) out[row + b] ^= 0x55; return out; }
        for (int at = 0; at + 8 <= now.length; at += 8) {
            long w = word(now, at);
            if (before != null && w == word(before, at) || address(w)) continue;
            LONGS.set(out, at, w ^ 1);
        }
        for (int at = now.length & ~7; at < now.length; at++) if (before == null || now[at] != before[at]) out[at] ^= 1;
        return out;
    }

    private static Object spoil(Function f, Object[] arguments, List<Region> all, List<byte[]> before, Object result) {
        for (int i = 0; i < all.size(); i++) {
            Region r = all.get(i);
            byte[] now = r.now();
            if (Arrays.equals(now, before.get(i))) continue;
            if (note(f.name + "/" + place(r, arguments), 1)) MemorySegment.copy(flipped(now, before.get(i)), 0, r.all, JAVA_BYTE, 0, now.length);
        }
        if (result instanceof Double d && note(f.name + "/result", 1)) return Double.longBitsToDouble(Double.doubleToRawLongBits(d) ^ 1);
        if (result instanceof Integer n && note(f.name + "/result", 1)) return n + 1;
        if (result instanceof Long n && note(f.name + "/result", 1)) return n + 1;
        return result;
    }

    // ------------------------------------------------------------------ the end

    /** Keeps a long piece in a file that has its checksum as its name. */
    private static String keep(byte[] piece) {
        try {
            String name = name(piece);
            Path file = Path.of(FILE).resolveSibling("pieces").resolve(name + ".gz");
            if (PIECES.add(name)) System.err.printf("TAPE: piece %s of %d bytes%n", name, piece.length);
            if (!Files.exists(file)) { Files.createDirectories(file.getParent()); 
                // a changed copy of an earlier one is written as what differs from that
                String base = WHOLE.entrySet().stream().filter(e -> Math.abs(e.getValue().length - piece.length) * 20L < piece.length).map(Map.Entry::getKey).findFirst().orElse("");
                byte[] alone = packed(piece, "", new byte[0]), short_ = base.isEmpty() ? alone : packed(piece, base, WHOLE.get(base));
                Files.write(file, short_.length * 2 < alone.length ? short_ : alone);
                if (short_.length * 2 >= alone.length) WHOLE.put(name, piece);
            }
            return name;
        } catch (IOException e) { throw new UncheckedIOException(e); }
    }

    /** Copies of what came earlier, however far away, then gzip, which looks back 32 kB only: how many bytes are new, these, how many to copy and from how far back.
     * Before that the name of a long piece, or none, whose content comes before the first byte. */
    private static byte[] packed(byte[] content, String base, byte[] before) throws IOException {
        byte[] in = Arrays.copyOf(before, before.length + content.length);
        System.arraycopy(content, 0, in, before.length, content.length);
        final int block = 32;
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        try (GZIPOutputStream zip = new GZIPOutputStream(out) { { def.setLevel(9); } }) {
            BiNumber number = n -> { while ((n & ~127L) != 0) { zip.write((int) (n & 127 | 128)); n >>>= 7; } zip.write((int) n); };
            number.write(base.length()); zip.write(base.getBytes()); number.write(content.length);
            Map<Long, Integer> seen = new HashMap<>();
            int from = before.length, indexed = 0;
            for (int i = before.length; i + block <= in.length; ) {
                for (; indexed + block <= i; indexed += block) seen.put(hash(in, indexed), indexed);
                Integer there = seen.get(hash(in, i));
                if (there == null || Arrays.mismatch(in, there, there + block, in, i, i + block) >= 0) { i++; continue; }
                int length = Arrays.mismatch(in, there, in.length, in, i, in.length);
                if (length < 0) length = in.length - i;
                number.write(i - from); zip.write(in, from, i - from); number.write(length); number.write(i - there);
                i += length;
                from = i;
            }
            number.write(in.length - from); zip.write(in, from, in.length - from);
        }
        return out.toByteArray();
    }
    private interface BiNumber { void write(long n) throws IOException; }
    private static long hash(byte[] b, int at) { long h = 0; for (int i = 0; i < 32; i += 8) h = (h ^ word(b, at + i)) * 0x9E3779B97F4A7C15L ^ h >>> 29; return h; }

    /** Set by a comparison that has found all bits equal: tools/record.sh throws the tape away if the exit status is not 0. */
    private static synchronized void finish() {
        try {
            if (broken) { System.err.println("TAPE: not kept"); Runtime.getRuntime().halt(4); }
            BY_FUNCTION.entrySet().stream().sorted((a, b) -> Long.compare(b.getValue()[1], a.getValue()[1])).limit(4)
                .forEach(e -> System.err.printf("TAPE: %s, %d calls, %d bytes%n", e.getKey(), e.getValue()[0], e.getValue()[1]));
            OUT.write(0);
            Files.write(Path.of(FILE), packed(OUT.toByteArray(), "", new byte[0]));
            System.err.printf("TAPE: %d bytes, %d before packing, %d functions, %d calls left out%n", Files.size(Path.of(FILE)), OUT.size(), NAMES.size(), left);
        } catch (Throwable e) { e.printStackTrace(); Runtime.getRuntime().halt(5); }
    }
}
